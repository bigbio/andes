"""Does a sequence-only prior separate decoys from targets of equal spectrum-match quality?

The novo step-1 feature is log P(peptide | spectrum) from a decoder trained on target PSMs only.
That model necessarily contains a language model over peptide sequences. This asks whether such a
prior, on its own, tells targets from decoys even when the spectrum match is equally good: if it
does, the feature carries label information that is not about the spectrum, and Percolator's
target-decoy symmetry does not hold for it.

The prior here is a character n-gram over residues, trained on tryptic peptides digested from the
target proteome -- the same population the decoder's labels come from, and never from the PIN rows
being scored. Two training sets are used:
  all   every tryptic peptide, so the PIN's own targets are included (memorisation + prior)
  held  the PIN's target peptides removed from training (prior only)
"""

import argparse
import gzip
import math
import random
import re
from collections import defaultdict
from pathlib import Path

ORDER = 4
RESIDUES = "ACDEFGHKLMNPQRSTVWY"
BRACKET = re.compile(r"\[[^\]]*\]|\{[^}]*\}|\([^)]*\)")


def clean(peptide: str) -> str:
    """The bare residues of a PIN peptide: flanks dropped, modifications dropped, I read as L."""
    core = peptide
    if len(core) > 4 and core[1] == "." and core[-2] == ".":
        core = core[2:-2]
    core = BRACKET.sub("", core)
    core = core.replace("I", "L").upper()
    return "".join(c for c in core if c in RESIDUES)


def proteins(path: Path) -> list[str]:
    seqs, cur = [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def digest(seq: str, missed: int = 2, low: int = 6, high: int = 40) -> list[str]:
    """Tryptic peptides: cut after K or R unless P follows."""
    sites = [0] + [i + 1 for i in range(len(seq) - 1) if seq[i] in "KR" and seq[i + 1] != "P"] + [len(seq)]
    out = []
    for a in range(len(sites) - 1):
        for b in range(a + 1, min(a + 2 + missed, len(sites))):
            pep = seq[sites[a] : sites[b]]
            if low <= len(pep) <= high:
                out.append(pep)
    return out


class Ngram:
    """Interpolated character n-gram over residues, trained on whole peptides."""

    def __init__(self, order: int = ORDER):
        self.order = order
        self.counts = [defaultdict(int) for _ in range(order + 1)]
        self.totals = [defaultdict(int) for _ in range(order + 1)]

    def add(self, peptide: str) -> None:
        text = "^" * (self.order - 1) + peptide + "$"
        for i in range(self.order - 1, len(text)):
            for k in range(1, self.order + 1):
                ctx = text[i - k + 1 : i]
                self.counts[k][(ctx, text[i])] += 1
                self.totals[k][ctx] += 1

    def logprob(self, peptide: str) -> float:
        """Mean log-probability per residue, so length does not dominate."""
        text = "^" * (self.order - 1) + peptide + "$"
        v = len(RESIDUES) + 1
        total = 0.0
        for i in range(self.order - 1, len(text)):
            p = 1.0 / v
            for k in range(1, self.order + 1):
                ctx = text[i - k + 1 : i]
                seen = self.totals[k][ctx]
                if seen:
                    q = (self.counts[k][(ctx, text[i])] + 0.1) / (seen + 0.1 * v)
                    p = 0.5 * q + 0.5 * p
            total += math.log(p)
        return total / max(len(peptide), 1)


def auc(pos: list[float], neg: list[float]) -> float:
    """Probability that a random `pos` scores above a random `neg`, ties counted half."""
    if not pos or not neg:
        return float("nan")
    merged = sorted([(v, 1) for v in pos] + [(v, 0) for v in neg])
    rank, i = {}, 0
    while i < len(merged):
        j = i
        while j < len(merged) and merged[j][0] == merged[i][0]:
            j += 1
        mean = (i + j + 1) / 2
        for k in range(i, j):
            rank[k] = mean
        i = j
    won = sum(rank[k] for k, (_, lab) in enumerate(merged) if lab == 1)
    return (won - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def rows(path: Path) -> list[dict]:
    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        at = {name: i for i, name in enumerate(head)}
        out = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(head):
                continue
            pep = clean(f[at["Peptide"]])
            if len(pep) >= 6:
                out.append({"label": int(f[at["Label"]]), "score": float(f[at["RankScore"]]), "peptide": pep})
        return out


def report(name: str, data: list[dict], model: Ngram, bins: int) -> dict:
    for r in data:
        r["prior"] = model.logprob(r["peptide"])
    tgt = [r for r in data if r["label"] == 1]
    dec = [r for r in data if r["label"] == -1]
    overall = auc([r["prior"] for r in tgt], [r["prior"] for r in dec])
    order = sorted(data, key=lambda r: r["score"])
    edges = [order[min(len(order) - 1, round(i * len(order) / bins))]["score"] for i in range(bins + 1)]
    strata, weights = [], []
    for a, b in zip(edges, edges[1:]):
        part = [r for r in data if a <= r["score"] <= b]
        p = [r["prior"] for r in part if r["label"] == 1]
        n = [r["prior"] for r in part if r["label"] == -1]
        if len(p) >= 15 and len(n) >= 15:
            strata.append(auc(p, n))
            weights.append(len(p) + len(n))
    matched = sum(a * w for a, w in zip(strata, weights)) / sum(weights) if weights else float("nan")
    return {
        "name": name,
        "targets": len(tgt),
        "decoys": len(dec),
        "auc": overall,
        "matched_auc": matched,
        "strata": len(strata),
        "target_mean": sum(r["prior"] for r in tgt) / max(len(tgt), 1),
        "decoy_mean": sum(r["prior"] for r in dec) / max(len(dec), 1),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pin", nargs="+", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--bins", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    peptides = sorted({p for seq in proteins(Path(args.fasta)) for p in digest(seq)})
    print(f"proteome: {len(peptides)} tryptic peptides from {args.fasta}")

    data = []
    for p in args.pin:
        got = rows(Path(p))
        print(f"{Path(p).name}: {len(got)} rows")
        data.extend(got)

    seen = {r["peptide"] for r in data if r["label"] == 1}
    merged = {p.replace("I", "L") for p in peptides}
    full = Ngram()
    for p in sorted(merged):
        full.add(p)
    held = Ngram()
    for p in sorted(merged - seen):
        held.add(p)
    print(f"training peptides: all {len(merged)}, held {len(merged - seen)} ({len(merged & seen)} PIN targets removed)")

    shuffled = list(data)
    random.Random(args.seed).shuffle(shuffled)
    for label, net in (("all", full), ("held", held)):
        got = report(label, data, net, args.bins)
        print(
            f"\n[{label}] targets {got['targets']}  decoys {got['decoys']}\n"
            f"  mean prior   target {got['target_mean']:+.4f}   decoy {got['decoy_mean']:+.4f}\n"
            f"  AUC target>decoy          {got['auc']:.4f}\n"
            f"  AUC matched on RankScore  {got['matched_auc']:.4f}  ({got['strata']} strata)"
        )


if __name__ == "__main__":
    main()
