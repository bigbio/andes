"""Train the de novo decoder on shards written by extract.py, evaluate on held-out datasets."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
import torch
from torch.nn import functional as F

import model
import shards
import vocab


def loss(net: model.Novo, b: dict[str, torch.Tensor], smoothing: float) -> tuple[torch.Tensor, torch.Tensor]:
    """Label-smoothed cross entropy over the tokens and the end token, and the token accuracy."""
    logp = net(b["mz"], b["intensity"], b["pad"], b["mass"], b["charge"], b["tokens"])
    tgt = model.targets(b["tokens"], b["lengths"])
    keep = tgt != vocab.PAD
    nll = -logp.gather(-1, tgt.unsqueeze(-1)).squeeze(-1)
    smooth = -logp.mean(-1)
    value = ((1 - smoothing) * nll + smoothing * smooth)[keep].mean()
    right = (logp.argmax(-1) == tgt)[keep].float().mean()
    return value, right


def schedule(step: int, total: int, warmup: int) -> float:
    """Learning-rate multiplier: linear warmup, then cosine decay to a tenth."""
    if step < warmup:
        return (step + 1) / warmup
    done = (step - warmup) / max(total - warmup, 1)
    return 0.1 + 0.9 * 0.5 * (1 + math.cos(math.pi * min(done, 1.0)))


def warmup(given: int | None, total: int) -> int:
    """Warmup steps, a sixth of the run unless given, so that a short probe warms up in proportion."""
    return given if given is not None else max(1, total // 6)


@torch.no_grad()
def evaluate(net: model.Novo, paths: list[Path], size: int, device: str, limit: int | None = None):
    """Teacher-forced token accuracy, greedy peptide recall, and per-spectrum (score, correct) for calibration."""
    net.eval()
    right = total = hits = count = 0
    scores: list[float] = []
    correct: list[float] = []
    for b in shards.batches(paths, size):
        b = {k: v.to(device) for k, v in b.items()}
        logp = net(b["mz"], b["intensity"], b["pad"], b["mass"], b["charge"], b["tokens"])
        tgt = model.targets(b["tokens"], b["lengths"])
        keep = tgt != vocab.PAD
        right += int(((logp.argmax(-1) == tgt) & keep).sum())
        total += int(keep.sum())
        out = model.greedy(net, b["mz"], b["intensity"], b["pad"], b["mass"], b["charge"], b["tokens"].shape[1] + 1)
        steps = out.shape[1]
        ended = out == vocab.EOS
        stop = torch.where(ended.any(1), ended.int().argmax(1), torch.full_like(out[:, 0], steps))
        decoded = out * (torch.arange(steps, device=device)[None] < stop[:, None])
        width = b["tokens"].shape[1]
        fit = torch.full((len(stop), width), vocab.PAD, dtype=out.dtype, device=device)
        shared = min(steps, width)
        fit[:, :shared] = decoded[:, :shared]
        at = stop.clamp(max=width)
        mean = model.token_logprobs(
            net(b["mz"], b["intensity"], b["pad"], b["mass"], b["charge"], fit), fit, at
        ).sum(1) / (at + 1)
        same = (stop == b["lengths"]) & (fit == b["tokens"]).all(1)
        hits += int(same.sum())
        count += len(stop)
        scores.extend(mean.tolist())
        correct.extend(same.float().tolist())
        if limit and count >= limit:
            break
    net.train()
    return {
        "token_accuracy": right / max(total, 1),
        "peptide_recall": hits / max(count, 1),
        "spectra": count,
    }, np.array(scores), np.array(correct)


def train(args: argparse.Namespace) -> dict:
    """Run the training loop and write the checkpoint, metrics and held-out scores into `args.out`."""
    torch.manual_seed(args.seed)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    cfg = model.Config(
        dim=args.dim,
        heads=args.heads,
        ff=args.ff,
        enc_layers=args.enc,
        dec_layers=args.dec,
        dropout=args.dropout,
    )
    net = model.Novo(cfg).to(args.device)
    warm = warmup(args.warmup, args.steps)
    opt = torch.optim.AdamW(net.parameters(), lr=args.lr, weight_decay=args.decay, betas=(0.9, 0.98))
    train_files = shards.files([Path(p) for p in args.train])
    valid_files = shards.files([Path(p) for p in args.valid])
    step, history, epoch = 0, [], 0
    net.train()
    while step < args.steps:
        for b in shards.batches(train_files, args.batch, args.seed + epoch):
            b = {k: v.to(args.device) for k, v in b.items()}
            for g in opt.param_groups:
                g["lr"] = args.lr * schedule(step, args.steps, warm)
            value, right = loss(net, b, args.smoothing)
            opt.zero_grad(set_to_none=True)
            value.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), args.clip)
            opt.step()
            step += 1
            if step % args.log == 0:
                history.append({"step": step, "loss": float(value), "token_accuracy": float(right)})
                print(json.dumps(history[-1]), flush=True)
            if step >= args.steps:
                break
        epoch += 1
    metrics, scores, correct = evaluate(net, valid_files, args.batch, args.device, args.valid_limit)
    torch.save({"config": cfg.__dict__, "state": net.state_dict(), "step": step}, out / "model.pt")
    np.savez(out / "valid.npz", scores=scores, correct=correct)
    result = {"seed": args.seed, "steps": step, "validation": metrics, "history": history}
    (out / "metrics.json").write_text(json.dumps(result, indent=1))
    return result


def parser() -> argparse.ArgumentParser:
    d = model.Config()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--train", nargs="+", required=True, help="shard files or directories, role train")
    p.add_argument("--valid", nargs="+", required=True, help="shard files or directories, role valid")
    p.add_argument("--out", required=True)
    p.add_argument("--steps", type=int, required=True)
    p.add_argument("--batch", type=int, default=64)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--lr", type=float, default=5e-4)
    p.add_argument("--warmup", type=int, default=None, help="warmup steps, a sixth of --steps when unset")
    p.add_argument("--decay", type=float, default=0.01)
    p.add_argument("--clip", type=float, default=1.0)
    p.add_argument("--smoothing", type=float, default=0.01)
    p.add_argument("--dropout", type=float, default=d.dropout, help="0 suits a single pass over the shards")
    p.add_argument("--log", type=int, default=100)
    p.add_argument("--valid-limit", type=int, default=20000)
    p.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    p.add_argument("--dim", type=int, default=d.dim)
    p.add_argument("--heads", type=int, default=d.heads)
    p.add_argument("--ff", type=int, default=d.ff)
    p.add_argument("--enc", type=int, default=d.enc_layers)
    p.add_argument("--dec", type=int, default=d.dec_layers)
    return p


if __name__ == "__main__":
    print(json.dumps(train(parser().parse_args())["validation"]))
