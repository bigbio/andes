"""Reading training shards and turning rows into model batches."""

import random
from collections.abc import Iterator
from pathlib import Path

import pyarrow.parquet as pq
import torch

import model
import vocab

PROTON = 1.007276466621
COLUMNS = ["mz", "intensity", "precursor_mz", "charge", "tokens"]


def files(roots: list[Path]) -> list[Path]:
    """Every parquet file under the given directories or files, in a stable order."""
    out: list[Path] = []
    for root in roots:
        out.extend([root] if root.is_file() else sorted(root.rglob("*.parquet")))
    return out


def reader(path: Path, chunk: int) -> Iterator[dict]:
    """Rows of one shard, read a chunk at a time."""
    for group in pq.ParquetFile(path).iter_batches(batch_size=chunk, columns=COLUMNS):
        yield from group.to_pylist()


def rows(
    paths: list[Path],
    seed: int | None = None,
    buffer: int = 20000,
    readers: int = 64,
    chunk: int = 512,
) -> Iterator[dict]:
    """Rows of the shards, every row once.

    Without a seed the shards are read in order, one after another. With a seed `readers` of them
    are read at once and each row is drawn from a reader at random, then passed through a shuffle
    buffer. One shard holds one run, so interleaving is what keeps a batch from being drawn out of
    a single run and instrument. The order is random but repeatable for a given seed.
    """
    rng = random.Random(seed)
    paths = list(paths)
    if seed is None:
        for path in paths:
            yield from reader(path, chunk)
        return
    rng.shuffle(paths)
    pending = list(paths)
    live: list[Iterator[dict]] = []
    while len(live) < readers and pending:
        live.append(reader(pending.pop(), chunk))
    pool: list[dict] = []
    while live:
        i = rng.randrange(len(live))
        row = next(live[i], None)
        if row is None:
            live.pop(i)
            if pending:
                live.append(reader(pending.pop(), chunk))
            continue
        if len(pool) < buffer:
            pool.append(row)
        else:
            k = rng.randrange(buffer)
            yield pool[k]
            pool[k] = row
    rng.shuffle(pool)
    yield from pool


def collate(batch: list[dict]) -> dict[str, torch.Tensor]:
    """Pad a list of rows into tensors; intensities become the square root of the fraction of the base peak."""
    b = len(batch)
    peaks = max(len(r["mz"]) for r in batch)
    n = max(len(r["tokens"]) for r in batch)
    mz = torch.zeros(b, peaks)
    inten = torch.zeros(b, peaks)
    pad = torch.ones(b, peaks, dtype=torch.bool)
    tokens = torch.full((b, n), vocab.PAD, dtype=torch.long)
    for i, r in enumerate(batch):
        k = len(r["mz"])
        top = max(max(r["intensity"]), 1e-12)
        mz[i, :k] = torch.tensor(r["mz"], dtype=torch.float32)
        inten[i, :k] = torch.tensor(r["intensity"], dtype=torch.float32).div(top).sqrt()
        pad[i, :k] = False
        tokens[i, : len(r["tokens"])] = torch.tensor(r["tokens"], dtype=torch.long)
    charge = torch.tensor([r["charge"] for r in batch], dtype=torch.long)
    mass = torch.tensor([r["precursor_mz"] for r in batch], dtype=torch.float64)
    return {
        "mz": mz,
        "intensity": inten,
        "pad": pad,
        "mass": ((mass - PROTON) * charge).to(torch.float32),
        "charge": model.charge_index(charge),
        "tokens": tokens,
        "lengths": torch.tensor([len(r["tokens"]) for r in batch], dtype=torch.long),
    }


def batches(paths: list[Path], size: int, seed: int | None = None) -> Iterator[dict[str, torch.Tensor]]:
    """Collated batches, the last one possibly smaller."""
    chunk: list[dict] = []
    for row in rows(paths, seed):
        chunk.append(row)
        if len(chunk) == size:
            yield collate(chunk)
            chunk = []
    if chunk:
        yield collate(chunk)
