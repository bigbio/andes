"""Export a trained decoder to two ONNX graphs plus a manifest, and check them against PyTorch."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import onnxruntime as ort
import torch

import calibrate
import model
import vocab

OPSET = 17
TOLERANCE = 1e-4


def cross_names(layers: int) -> list[str]:
    """Graph names of the cross-attention keys and values, two per decoder layer."""
    return [f"cross_{part}{i}" for i in range(layers) for part in ("k", "v")]


class Encoder(torch.nn.Module):
    """Encoder graph. Every input is float32, which is the only element type onnx-infer sends.

    It returns the decoder's cross-attention keys and values beside the memory. They are a
    projection of the memory over every peak, so computing them here once a spectrum keeps them
    out of the decoder, which runs once per peptide and once per beam step.
    """

    def __init__(self, net: model.Novo):
        super().__init__()
        self.net = net

    def forward(self, mz, intensity, pad):
        memory = self.net.encode(mz, intensity, pad)
        out = [memory]
        for k, v in self.net.cross_context(memory):
            out += [k, v]
        return tuple(out)


class Decoder(torch.nn.Module):
    """Decoder graph. `charge` and `tokens` arrive as float32 and are cast to the embedding index."""

    def __init__(self, net: model.Novo):
        super().__init__()
        self.net = net

    def forward(self, pad, mass, charge, tokens, *cross):
        kv = [(cross[i], cross[i + 1]) for i in range(0, len(cross), 2)]
        return self.net.decode_with(
            kv, pad, mass, charge.to(torch.int64), tokens.to(torch.int64)
        )


def as_graph(fx: dict[str, torch.Tensor]) -> dict[str, torch.Tensor]:
    """The fixture with every tensor as float32, the way the graphs take them."""
    return {k: v.to(torch.float32) for k, v in fx.items()}


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


FNV1A64_OFFSET = 0xCBF29CE484222325
FNV1A64_PRIME = 0x100000001B3
MASK64 = (1 << 64) - 1


def fingerprint() -> int:
    """FNV-1a 64 over vocab.tsv then deltas.tsv, the value `novo::vocab::fingerprint` recomputes.

    onnx-infer refuses a model whose manifest does not carry this value, so the decoder can never
    be scored with token ids from a different table.
    """
    h = FNV1A64_OFFSET
    for path in (vocab.VOCAB, vocab.DELTAS):
        for b in Path(path).read_bytes():
            h = ((h ^ b) * FNV1A64_PRIME) & MASK64
    return h


def fixture(cfg: model.Config) -> dict[str, torch.Tensor]:
    """A small deterministic batch used to trace the graphs and to compare them with PyTorch."""
    g = torch.Generator().manual_seed(0)
    b, peaks, n = 2, 17, 6
    pad = torch.zeros(b, peaks, dtype=torch.bool)
    pad[1, 12:] = True
    return {
        "mz": torch.rand(b, peaks, generator=g) * 1500 + 100,
        "intensity": torch.rand(b, peaks, generator=g),
        "pad": pad,
        "mass": torch.rand(b, generator=g) * 3000 + 500,
        "charge": torch.randint(1, 5, (b,), generator=g),
        "tokens": torch.randint(3, cfg.size, (b, n), generator=g),
    }


def export(net: model.Novo, out: Path, table: list[tuple[float, float]]) -> dict:
    """Write encoder.onnx, decoder.onnx and manifest.json into `out`; raise if ONNX and PyTorch disagree."""
    out.mkdir(parents=True, exist_ok=True)
    net.eval()
    fx = fixture(net.cfg)
    gx = as_graph(fx)
    names = cross_names(net.cfg.dec_layers)
    with torch.no_grad():
        memory = net.encode(fx["mz"], fx["intensity"], fx["pad"])
        cross = net.cross_context(memory)
        expected = net.decode_with(cross, fx["pad"], fx["mass"], fx["charge"], fx["tokens"])
    flat = [t for kv in cross for t in kv]
    peaks_axis = {0: "b", 1: "p"}
    kv_axes = {0: "b", 2: "p"}
    torch.onnx.export(
        Encoder(net), (gx["mz"], gx["intensity"], gx["pad"]), out / "encoder.onnx", opset_version=OPSET,
        input_names=["mz", "intensity", "pad"], output_names=["memory", *names],
        dynamic_axes={
            "mz": peaks_axis, "intensity": peaks_axis, "pad": peaks_axis, "memory": peaks_axis,
            **{name: kv_axes for name in names},
        },
    )
    torch.onnx.export(
        Decoder(net), (gx["pad"], gx["mass"], gx["charge"], gx["tokens"], *flat), out / "decoder.onnx",
        opset_version=OPSET, input_names=["pad", "mass", "charge", "tokens", *names], output_names=["logp"],
        dynamic_axes={
            "pad": peaks_axis, "mass": {0: "b"}, "charge": {0: "b"},
            "tokens": {0: "b", 1: "n"}, "logp": {0: "b", 1: "n"},
            **{name: kv_axes for name in names},
        },
    )
    enc = ort.InferenceSession(str(out / "encoder.onnx"), providers=["CPUExecutionProvider"])
    dec = ort.InferenceSession(str(out / "decoder.onnx"), providers=["CPUExecutionProvider"])
    encoded = enc.run(None, {k: gx[k].numpy() for k in ("mz", "intensity", "pad")})
    mem, got_cross = encoded[0], encoded[1:]
    got = dec.run(
        None,
        {
            **{k: gx[k].numpy() for k in ("pad", "mass", "charge", "tokens")},
            **dict(zip(names, got_cross)),
        },
    )[0]
    keep = (~fx["pad"]).numpy()
    drift = max(
        float(np.abs(mem - memory.numpy())[keep].max()),
        float(np.abs(got - expected.numpy()).max()),
        max(float(np.abs(a - b.numpy()).max()) for a, b in zip(got_cross, flat)),
    )
    if drift > TOLERANCE:
        raise ValueError(f"ONNX output differs from PyTorch by {drift:.2e}")
    manifest = {
        "config": net.cfg.__dict__,
        "vocab_sha256": sha256(vocab.VOCAB),
        "vocab_fnv1a64": fingerprint(),
        "encoder_sha256": sha256(out / "encoder.onnx"),
        "decoder_sha256": sha256(out / "decoder.onnx"),
        "max_tokens": net.cfg.max_tokens,
        "max_charge": model.MAX_CHARGE,
        "top_peaks": model.TOP_PEAKS,
        "cross_layers": net.cfg.dec_layers,
        "heads": net.cfg.heads,
        "head_dim": net.cfg.dim // net.cfg.heads,
        "confidence": [list(k) for k in table],
        "fixture_drift": drift,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    return manifest


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", required=True, help="training output directory with model.pt and valid.npz")
    p.add_argument("--out", required=True)
    args = p.parse_args()
    run = Path(args.run)
    saved = torch.load(run / "model.pt", map_location="cpu", weights_only=True)
    net = model.Novo(model.Config(**saved["config"]))
    net.load_state_dict(saved["state"])
    held = np.load(run / "valid.npz")
    manifest = export(net, Path(args.out), calibrate.fit(held["scores"], held["correct"]))
    print(json.dumps({k: v for k, v in manifest.items() if k != "confidence"}))


if __name__ == "__main__":
    main()
