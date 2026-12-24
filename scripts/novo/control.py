"""Two controls on the sequence-prior result.

1. Reversal control. Reverse the PIN's own target peptides, keeping the C-terminal residue, which
   is how the novo design builds candidate decoys. If reversed targets score like the real decoys,
   the prior is reading how a decoy is built -- that is, the label -- and not the spectrum.

2. Weak-target control. Targets in the lowest RankScore band are mostly wrong. Comparing those with
   decoys in the same band asks the question target-decoy symmetry actually requires: are incorrect
   targets and decoys indistinguishable to this feature?
"""

import argparse
from pathlib import Path

from symmetry import Ngram, auc, digest, proteins, rows


def flip(peptide: str) -> str:
    """Reverse the residues before the last one, as the design's candidate decoys do."""
    return peptide[-2::-1] + peptide[-1] if len(peptide) > 1 else peptide


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pin", nargs="+", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--band", type=float, default=0.25)
    args = ap.parse_args()

    merged = {p.replace("I", "L") for seq in proteins(Path(args.fasta)) for p in digest(seq)}
    data: list[dict] = []
    for p in args.pin:
        data.extend(rows(Path(p)))
    seen = {r["peptide"] for r in data if r["label"] == 1}

    net = Ngram()
    for p in sorted(merged - seen):
        net.add(p)
    for r in data:
        r["prior"] = net.logprob(r["peptide"])

    tgt = [r for r in data if r["label"] == 1]
    dec = [r for r in data if r["label"] == -1]
    flipped = [net.logprob(flip(r["peptide"])) for r in tgt]

    print(f"prior trained on {len(merged - seen)} proteome peptides, none of them a PIN target\n")
    print("1. reversal control")
    print(f"   targets                      mean {sum(r['prior'] for r in tgt) / len(tgt):+.4f}")
    print(f"   the same targets, reversed   mean {sum(flipped) / len(flipped):+.4f}")
    print(f"   search decoys                mean {sum(r['prior'] for r in dec) / len(dec):+.4f}")
    print(f"   AUC target > its own reversal   {auc([r['prior'] for r in tgt], flipped):.4f}")
    print(f"   AUC reversed target > decoy     {auc(flipped, [r['prior'] for r in dec]):.4f}")

    cut = sorted(r["score"] for r in data)[max(0, round(args.band * len(data)) - 1)]
    weak_t = [r["prior"] for r in tgt if r["score"] <= cut]
    weak_d = [r["prior"] for r in dec if r["score"] <= cut]
    print(f"\n2. weak-target control (RankScore <= {cut:g}, the lowest {args.band:.0%} of rows)")
    print(f"   targets {len(weak_t)}  decoys {len(weak_d)}")
    print(f"   mean prior   target {sum(weak_t) / max(len(weak_t), 1):+.4f}   decoy {sum(weak_d) / max(len(weak_d), 1):+.4f}")
    print(f"   AUC target > decoy among weak rows   {auc(weak_t, weak_d):.4f}")


if __name__ == "__main__":
    main()
