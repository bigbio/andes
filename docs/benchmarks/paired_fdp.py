#!/usr/bin/env python3
"""Protein groups at 1% protein FDR and their FDP, by the paired entrapment estimator.

    paired_fdp.py andes    <out>.pg.parquet         database.fasta   (`andes inference`; needs pyarrow)
    paired_fdp.py andes    <out>.protein_groups.tsv database.fasta   (a search with `--protein-fdr`)
    paired_fdp.py fragpipe protein.tsv              database.fasta

The database is one of `build_shuffled_entrap.py`: every sample protein has one entrapment
partner, whose accession carries `ENTRAP_`. Prints the groups accepted, how many of them hold
entrapment proteins only, and the FDP in percent; two values when a group and its partner
have the same score, one for each order.

ESTIMATOR (paired, k = 1; Wen et al., Nat. Methods 2025, doi:10.1038/s41592-025-02719-x)
    FDP = (N_E + N(E >= s > T) + 2 x N(E > T >= s)) / N
  N groups are accepted at the score cut s, N_E of them entrapment groups E; T is the score of
  the sample partner of E. An accepted entrapment group counts 2 when its partner is not
  accepted, 3 when the partner is accepted with a lower score, and 1 when the partner scores
  higher.

INPUT
  andes: the cut is a group q-value of 0.01 over all runs (`global_qvalue` in Parquet), applied here; run with `--protein-fdr` 0.01 or more.
  FragPipe: `protein.tsv` holds the groups its own filter accepted; the score is the protein
  probability, then the probability of the top peptide.
"""
import csv
import sys

TAG = "ENTRAP_"
DECOY = "XXX"
FDR = 0.01


def paired(groups, known):
    """`groups`: accepted [(accessions, score)]; `known`: the accessions of the sample proteins.
    Returns the entrapment groups and the FDP bounds in percent."""
    best = {}
    for accessions, score in groups:
        for a in accessions:
            best[a] = max(score, best.get(a, score))
    hits = low = high = 0
    for accessions, score in groups:
        if not all(TAG in a for a in accessions):
            continue
        hits += 1
        partner = accessions[0].replace(TAG, "")
        if partner not in known:
            raise ValueError(f"{accessions[0]} has no partner {partner} in the database")
        if partner not in best:
            low, high = low + 2, high + 2
        elif best[partner] < score:
            low, high = low + 3, high + 3
        elif best[partner] == score:
            low, high = low + 1, high + 3
        else:
            low, high = low + 1, high + 1
    n = max(len(groups), 1)
    return hits, 100 * low / n, 100 * high / n


def sample_proteins(fasta):
    with open(fasta) as f:
        names = (line[1:].split()[0] for line in f if line.startswith(">"))
        return {a for a in names if TAG not in a}


def andes_groups(path):
    if path.endswith(".tsv"):
        with open(path, newline="") as f:
            return [(r["accessions"].split(";"), float(r["best_score"]))
                    for r in csv.DictReader(f, delimiter="\t")
                    if not r["lead"].startswith(DECOY) and float(r["protein_q"]) <= FDR]
    import pyarrow.parquet as pq
    return [(r["pg_accessions"], r["additional_scores"][0]["score_value"])
            for r in pq.read_table(path).to_pylist()
            if not r["is_decoy"] and r["global_qvalue"] is not None and r["global_qvalue"] <= FDR]


def fragpipe_groups(path):
    out = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            same = (r["Indistinguishable Proteins"] or "").split(",")
            accessions = [r["Protein"], *(a.strip() for a in same if a.strip())]
            out.append((accessions, (float(r["Protein Probability"]), float(r["Top Peptide Probability"]))))
    return out


READERS = {"andes": andes_groups, "fragpipe": fragpipe_groups}


def main(argv):
    if len(argv) != 3 or argv[0] not in READERS:
        sys.exit(__doc__.split("\n\n")[1])
    groups = READERS[argv[0]](argv[1])
    hits, low, high = paired(groups, sample_proteins(argv[2]))
    fdp = f"{low:.2f}" if low == high else f"{low:.2f}-{high:.2f}"
    print(f"groups {len(groups)}  entrapment {hits}  FDP {fdp}%")


if __name__ == "__main__":
    main(sys.argv[1:])
