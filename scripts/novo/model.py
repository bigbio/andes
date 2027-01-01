"""Encoder-decoder transformer that reads a centroided MS2 spectrum and writes peptide tokens."""

import math
from dataclasses import dataclass

import torch
from torch import nn
from torch.nn import functional as F

import vocab

MAX_CHARGE = 10
TOP_PEAKS = 200
NEG = -1.0e9
WAVE_MIN = 0.001
WAVE_MAX = 10000.0


def charge_index(charge: torch.Tensor) -> torch.Tensor:
    """A precursor charge as a row of the charge embedding, charges above the table sharing its last row.

    The capping happens here and not inside `decode`, so that it stays out of the exported graph:
    torch writes an integer `clamp` as an ONNX `Clip` whose element type tract will not analyse,
    which made every decoder fail to load under the default backend. The graph's `charge` input is
    therefore the embedding row, and each caller maps a precursor charge to it through this
    function. `onnx_infer::novo` caps it the same way from the manifest's `max_charge`, and a
    precursor's mass is computed from its true charge, never from the capped one.
    """
    return charge.clamp(0, MAX_CHARGE)


@dataclass(frozen=True)
class Config:
    """Model sizes. The defaults give about 28 M parameters."""

    size: int = vocab.size()
    dim: int = 512
    heads: int = 8
    ff: int = 1024
    enc_layers: int = 6
    dec_layers: int = 5
    dropout: float = 0.0
    max_tokens: int = vocab.MAX_TOKENS


class Fourier(nn.Module):
    """Sinusoidal encoding of a real number on geometrically spaced wavelengths."""

    def __init__(self, dim: int):
        super().__init__()
        half = dim // 2
        steps = torch.arange(half, dtype=torch.float32) / max(half - 1, 1)
        wave = WAVE_MIN * (WAVE_MAX / WAVE_MIN) ** steps
        self.register_buffer("freq", 2.0 * math.pi / wave, persistent=False)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        phase = x.unsqueeze(-1) * self.freq
        return torch.cat([phase.sin(), phase.cos()], dim=-1)


class Attention(nn.Module):
    """Multi-head attention written out so that it exports to ONNX unchanged."""

    def __init__(self, dim: int, heads: int, dropout: float):
        super().__init__()
        self.heads = heads
        self.scale = 1.0 / math.sqrt(dim // heads)
        self.q = nn.Linear(dim, dim)
        self.kv = nn.Linear(dim, 2 * dim)
        self.out = nn.Linear(dim, dim)
        self.drop = nn.Dropout(dropout)

    def context(self, ctx: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Keys and values of `ctx`, each (batch, heads, ctx, head).

        They depend on the context alone, so a caller that attends to one context many times -- the
        decoder reading a spectrum's memory, once per peptide and once per beam step -- computes
        them once instead of once per call. That projection runs over every memory slot, so it is
        the larger part of a decoder pass over a short peptide.
        """
        b, m, d = ctx.shape
        h = self.heads
        kv = self.kv(ctx).view(b, m, 2, h, d // h).permute(2, 0, 3, 1, 4)
        return kv[0], kv[1]

    def attend(
        self, x: torch.Tensor, k: torch.Tensor, v: torch.Tensor, bias: torch.Tensor
    ) -> torch.Tensor:
        b, n, d = x.shape
        h = self.heads
        q = self.q(x).view(b, n, h, d // h).transpose(1, 2)
        score = q @ k.transpose(-1, -2) * self.scale + bias
        att = self.drop(score.softmax(-1))
        return self.out((att @ v).transpose(1, 2).reshape(b, n, d))

    def forward(self, x: torch.Tensor, ctx: torch.Tensor, bias: torch.Tensor) -> torch.Tensor:
        k, v = self.context(ctx)
        return self.attend(x, k, v, bias)


class Block(nn.Module):
    """Pre-norm block: self attention, optional cross attention, feed forward."""

    def __init__(self, cfg: Config, cross: bool):
        super().__init__()
        self.n1 = nn.LayerNorm(cfg.dim)
        self.self_att = Attention(cfg.dim, cfg.heads, cfg.dropout)
        self.cross = cross
        if cross:
            self.n2 = nn.LayerNorm(cfg.dim)
            self.cross_att = Attention(cfg.dim, cfg.heads, cfg.dropout)
        self.n3 = nn.LayerNorm(cfg.dim)
        self.ff = nn.Sequential(
            nn.Linear(cfg.dim, cfg.ff), nn.GELU(), nn.Dropout(cfg.dropout), nn.Linear(cfg.ff, cfg.dim)
        )
        self.drop = nn.Dropout(cfg.dropout)

    def forward(self, x, self_bias, cross=None, memory_bias=None):
        """One block. `cross` is the memory's keys and values, from `Attention.context`."""
        y = self.n1(x)
        x = x + self.drop(self.self_att(y, y, self_bias))
        if self.cross:
            k, v = cross
            x = x + self.drop(self.cross_att.attend(self.n2(x), k, v, memory_bias))
        return x + self.drop(self.ff(self.n3(x)))


def key_bias(pad: torch.Tensor) -> torch.Tensor:
    """Additive attention bias from a padding mask (True marks padding), shaped for all heads and queries."""
    return pad[:, None, None, :].to(torch.float32) * NEG


def causal_table(n: int) -> torch.Tensor:
    """Additive bias that stops a position from attending to later ones, for every length up to `n`.

    The decoder's token axis is dynamic, so building the mask from it writes ONNX nodes whose
    shapes are only known at run time, which tract will not translate. A table of the longest
    sequence the model accepts is a constant in the graph, and a prefix of it is the mask for a
    shorter one, so the exported graph holds a Slice and no shape arithmetic.
    """
    return torch.triu(torch.ones(n, n), 1)[None, None] * NEG


class Novo(nn.Module):
    """Spectrum in, token log-probabilities out.

    The decoder reads a precursor vector, then the start token, then the peptide tokens, and
    predicts each peptide token and the end token from the position before it.
    """

    def __init__(self, cfg: Config = Config()):
        super().__init__()
        self.cfg = cfg
        d = cfg.dim
        self.mz = Fourier(d)
        self.peak_in = nn.Linear(1, d)
        self.enc = nn.ModuleList([Block(cfg, False) for _ in range(cfg.enc_layers)])
        self.enc_norm = nn.LayerNorm(d)
        self.mass = Fourier(d)
        self.charge = nn.Embedding(MAX_CHARGE + 1, d)
        self.tok = nn.Embedding(cfg.size, d, padding_idx=vocab.PAD)
        self.pos = nn.Embedding(cfg.max_tokens + 2, d)
        self.dec = nn.ModuleList([Block(cfg, True) for _ in range(cfg.dec_layers)])
        self.dec_norm = nn.LayerNorm(d)
        self.head = nn.Linear(d, cfg.size)
        self.register_buffer("causal", causal_table(cfg.max_tokens + 2), persistent=False)

    def encode(self, mz: torch.Tensor, intensity: torch.Tensor, pad: torch.Tensor) -> torch.Tensor:
        """Peaks (batch, peaks) with a padding mask to a memory (batch, peaks, dim)."""
        x = self.mz(mz) + self.peak_in(intensity.unsqueeze(-1))
        bias = key_bias(pad)
        for block in self.enc:
            x = block(x, bias)
        return self.enc_norm(x)

    def cross_context(self, memory: torch.Tensor) -> list[tuple[torch.Tensor, torch.Tensor]]:
        """Each decoder layer's cross-attention keys and values for one memory.

        These depend on the spectrum alone, so they are computed once per spectrum and reused by
        every peptide scored against it and by every beam step; `decode` is then free of work that
        grows with the peak count.
        """
        return [block.cross_att.context(memory) for block in self.dec]

    def decode(
        self,
        memory: torch.Tensor,
        pad: torch.Tensor,
        mass: torch.Tensor,
        charge: torch.Tensor,
        tokens: torch.Tensor,
    ) -> torch.Tensor:
        """Log-probabilities (batch, n + 1, vocab) for the next token after the start token and each of the n peptide tokens.

        `charge` is a row of the charge embedding, which [`charge_index`] builds from a precursor
        charge; a value above `MAX_CHARGE` is out of range here rather than capped.

        The start-token column is built from `mass`, which holds one value per sequence whatever
        the token count, and the positions and the causal mask are sliced from tables rather than
        built per call, so that nothing here turns the batch or token axis into a value: an ONNX
        graph that computes a shape at run time is one tract will not translate, and this graph is
        loaded by tract in every default build.
        """
        return self.decode_with(self.cross_context(memory), pad, mass, charge, tokens)

    def decode_with(
        self,
        cross: list[tuple[torch.Tensor, torch.Tensor]],
        pad: torch.Tensor,
        mass: torch.Tensor,
        charge: torch.Tensor,
        tokens: torch.Tensor,
    ) -> torch.Tensor:
        """`decode` from a memory whose cross-attention keys and values are already projected."""
        b, n = tokens.shape
        prec = (self.mass(mass) + self.charge(charge)).unsqueeze(1)
        start = (mass * 0).to(tokens.dtype)[:, None] + vocab.BOS
        x = torch.cat([prec, self.tok(torch.cat([start, tokens], 1))], 1)
        x = x + self.pos.weight[: n + 2]
        self_bias = self.causal[:, :, : n + 2, : n + 2]
        memory_bias = key_bias(pad)
        for block, kv in zip(self.dec, cross):
            x = block(x, self_bias, kv, memory_bias)
        return self.head(self.dec_norm(x[:, 1:])).log_softmax(-1)

    def forward(self, mz, intensity, pad, mass, charge, tokens):
        return self.decode(self.encode(mz, intensity, pad), pad, mass, charge, tokens)


def parameters(model: nn.Module) -> int:
    """Number of trainable parameters."""
    return sum(p.numel() for p in model.parameters() if p.requires_grad)


def targets(tokens: torch.Tensor, lengths: torch.Tensor) -> torch.Tensor:
    """Teacher-forcing targets (batch, n + 1): the tokens followed by the end token at each sequence's own end, padding after."""
    b, n = tokens.shape
    out = torch.full((b, n + 1), vocab.PAD, dtype=tokens.dtype, device=tokens.device)
    out[:, :n] = tokens
    out[torch.arange(b, device=tokens.device), lengths] = vocab.EOS
    return out


def token_logprobs(logp: torch.Tensor, tokens: torch.Tensor, lengths: torch.Tensor) -> torch.Tensor:
    """Per-token log-probability of each peptide token and the end token, zero past the end."""
    tgt = targets(tokens, lengths)
    got = logp.gather(-1, tgt.unsqueeze(-1)).squeeze(-1)
    keep = torch.arange(tgt.shape[1], device=tokens.device)[None] <= lengths[:, None]
    return got * keep


@torch.no_grad()
def greedy(model: Novo, mz, intensity, pad, mass, charge, steps: int | None = None) -> torch.Tensor:
    """Greedy decoding: the token ids written until every sequence has produced the end token or `steps` is reached.

    Never writes more than `max_tokens` peptide tokens and the end token, which is what the
    position table holds; a larger `steps` is capped to that.
    """
    cap = model.cfg.max_tokens + 1
    steps = min(steps or cap, cap)
    cross = model.cross_context(model.encode(mz, intensity, pad))
    out = torch.zeros((mz.shape[0], 0), dtype=torch.long, device=mz.device)
    for _ in range(steps):
        logp = model.decode_with(cross, pad, mass, charge, out)
        nxt = logp[:, -1].argmax(-1, keepdim=True)
        out = torch.cat([out, nxt], 1)
        if bool(((out == vocab.EOS).any(1)).all()):
            break
    return out
