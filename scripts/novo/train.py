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


def save(path: Path, cfg: model.Config, net: model.Novo, opt: torch.optim.Optimizer, step: int, epoch: int) -> None:
    """Write the checkpoint beside its target and rename it, so a run that dies mid-write leaves the last one intact."""
    tmp = path.with_suffix(".tmp")
    torch.save(
        {
            "config": cfg.__dict__,
            "state": net.state_dict(),
            "optimizer": opt.state_dict(),
            "step": step,
            "epoch": epoch,
        },
        tmp,
    )
    tmp.replace(path)


def warmup(given: int | None, total: int) -> int:
    """Warmup steps, a sixth of the run unless given, so that a short probe warms up in proportion."""
    return given if given is not None else max(1, total // 6)


def separation(scores: np.ndarray, correct: np.ndarray) -> float | None:
    """Area under the ROC curve of `scores` separating the calls `correct` marks right from the rest.

    This is the number the plan calls the decoy AUC, measured without decoys, because there are
    none to measure against: `extract.py` drops decoy PSMs, and a de novo call has no decoy
    counterpart in any case, since the model writes a sequence rather than retrieving one. What the
    arm's Percolator feature needs to be worth its column is exactly what this measures, that a
    high confidence means a right answer; a model may be accurate and still score its mistakes as
    highly as its hits, and the accuracy figures beside this one would not show it.

    Ties count as half, so a model that gives every spectrum the same confidence scores 0.5 rather
    than looking perfect or useless by the order the rows happen to arrive in. `None` where every
    call is right or every call is wrong: a rate of separating two classes says nothing when the
    evaluation holds one.
    """
    right = correct > 0.5
    hits, misses = int(right.sum()), int((~right).sum())
    if hits == 0 or misses == 0:
        return None
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty(len(scores), dtype=float)
    ranks[order] = np.arange(1, len(scores) + 1)
    _, inverse = np.unique(scores, return_inverse=True)
    ranks = (np.bincount(inverse, weights=ranks) / np.bincount(inverse))[inverse]
    return float((ranks[right].sum() - hits * (hits + 1) / 2) / (hits * misses))


@torch.no_grad()
def evaluate(net: model.Novo, paths: list[Path], size: int, device: str, limit: int | None = None):
    """Teacher-forced token accuracy, greedy peptide recall, confidence separation, and per-spectrum (score, correct)."""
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
    kept, marked = np.array(scores), np.array(correct)
    return {
        "token_accuracy": right / max(total, 1),
        "peptide_recall": hits / max(count, 1),
        "separation": separation(kept, marked),
        "spectra": count,
    }, kept, marked


def train(args: argparse.Namespace) -> dict:
    """Run the training loop and write the checkpoint, metrics and held-out scores into `args.out`.

    A checkpoint already in `args.out` is resumed from, so a preempted job continues when it is
    requeued with the same command. The step and epoch counts carry over; the epoch's rows are read
    again from its start, so a resumed run repeats at most the part of one epoch it had reached.
    """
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
    saved = out / "model.pt"
    if saved.exists():
        held = torch.load(saved, map_location=args.device, weights_only=True)
        if held["config"] != cfg.__dict__:
            raise SystemExit(f"{saved} holds a model of a different shape; train it into another --out")
        net.load_state_dict(held["state"])
        opt.load_state_dict(held["optimizer"])
        step, epoch = held["step"], held["epoch"]
        print(f"resuming from step {step} of {args.steps}", flush=True)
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
            if step % args.checkpoint == 0:
                save(saved, cfg, net, opt, step, epoch)
            if step >= args.steps:
                break
        epoch += 1
    metrics, scores, correct = evaluate(net, valid_files, args.batch, args.device, args.valid_limit)
    save(saved, cfg, net, opt, step, epoch)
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
    p.add_argument("--checkpoint", type=int, default=1000, help="steps between checkpoints; --out is resumed from one")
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
