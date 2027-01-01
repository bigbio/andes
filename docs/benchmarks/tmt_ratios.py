#!/usr/bin/env python3
"""Protein ratios of TMT known-ratio sets: andes with mokume against FragPipe and MaxQuant.

    tmt_ratios.py <data folder> [--out results.json] [--draws 1000] [--processes 8]

Needs numpy and pandas. The sets, their true amounts and the acquisitions of each block are in
`configs/tmt_ratios.json`. The data folder has one folder per acquisition of that file:

    database.fasta                     the database all three tools searched
    andes/<seed>/ratios.csv            mokume protein table; samples are named P<plex>C<channel, from 00>
    andes/<seed>/protein_groups.tsv    andes protein groups
    fragpipe/abundance_gene_MD.tsv     FragPipe gene table; channels annotated plex<plex>_<channel, from 01>
    fragpipe/protein.tsv               FragPipe protein groups
    maxquant/proteinGroups.txt         MaxQuant protein table

MEASURES
  A protein is a gene for every tool, because FragPipe's table has one row per gene: an accession
  takes the gene name of its database entry, or stands for itself without one.
  Every table is centred the same way: each protein on its own mean, each channel on the median of
  the background species.
  quantified  proteins with a value at every amount of the set (with several plexes: per plex)
  error       median over the changed proteins of the root mean square difference to the true log2
              ratios. Compared between two tools on the proteins that both quantify
  found       changed proteins whose shift passes the cut that 1, 2, 3, 4 and 5% of the background
              proteins pass; mean of the five cuts, summed over the comparisons of the set
  kept        median slope of the measured on the true log2 ratios; 1 is no compression
  The shift is a moderated t statistic where a set has replicate channels, else the log2 ratio.

COMPARISON
  Every value is andes over the tool, once per andes decoy seed: the mean over the seeds, their range,
  and a 95% interval from resampled proteins. Blocks with several acquisitions average the errors and
  sum the counts; the pooled values are geometric means over the blocks.
"""
import argparse
import csv
import json
import re
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

CONFIG = Path(__file__).resolve().parent / "configs" / "tmt_ratios.json"
LABELS = ("126 127N 127C 128N 128C 129N 129C 130N 130C 131N 131C 132N 132C 133N 133C 134N 134C 135N").split()
FDR = 0.01
CUTS = (0.01, 0.02, 0.03, 0.04, 0.05)
NOT_SAMPLE = re.compile(r"^(XXX|DECOY|REV_|rev_|CON__)|ENTRAP|CONTAM|contaminant|Cont_")
TOOLS = ("FragPipe", "MaxQuant")
BACKGROUND, CHANGED = "background", "changed"


def accession(name):
    return name.split("|")[1] if name.count("|") >= 2 else name


def read_species(fasta, design):
    """Accession to background, changed or None (another organism), and accession to gene."""
    species, names = {}, {}
    with open(fasta) as f:
        for line in f:
            if not line.startswith(">") or NOT_SAMPLE.search(line[1:]):
                continue
            entry = line[1:].split()[0]
            a = accession(entry)
            kind = next((k for k in (BACKGROUND, CHANGED) if entry.endswith("_" + design[k])), None)
            species.setdefault(a, kind)
            gene = re.search(r" GN=(\S+)", line)
            names.setdefault(a, gene[1] if gene else a)
    return species, names


def columns(table, plexes, channels, column):
    missing = np.full(len(table), np.nan)
    return {p: np.stack([table[column(p, c)].to_numpy(float) if column(p, c) in table else missing
                         for c in range(channels)], 1) for p in plexes}


def andes_table(folder, plexes, channels):
    accepted, groups, trapped = set(), 0, 0
    with open(folder / "protein_groups.tsv", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if float(r["protein_q"]) <= FDR and not r["lead"].startswith("XXX"):
                groups += 1
                trapped += "ENTRAP" in r["lead"]
                accepted.update(accession(a) for a in r["accessions"].split(";"))
    table = pd.read_csv(folder / "ratios.csv", index_col=0)
    members = [[accession(a) for a in str(i).split(";")] for i in table.index]
    keep = np.array([not accepted.isdisjoint(m) for m in members])
    values = columns(table[keep], plexes, channels, lambda p, c: f"P{p}C{c:02d}")
    return [m for m, k in zip(members, keep) if k], values, (groups, trapped)


def fragpipe_table(folder, plexes, channels):
    table = pd.read_csv(folder / "abundance_gene_MD.tsv", sep="\t")
    values = columns(table, plexes, channels, lambda p, c: f"plex{p}_{c + 1:02d}")
    groups = pd.read_csv(folder / "protein.tsv", sep="\t").Protein.astype(str)
    return ([[accession(str(a))] for a in table.ProteinID], {p: 2 ** v for p, v in values.items()},
            (len(groups), int(groups.str.contains("ENTRAP").sum())))


def maxquant_table(folder, plexes, channels):
    table = pd.read_csv(folder / "proteinGroups.txt", sep="\t", low_memory=False)
    for flag in ("Reverse", "Potential contaminant", "Only identified by site"):
        table = table[table[flag] != "+"]

    def channel(p, c):
        name = f"Reporter intensity corrected {c + 1}"
        found = [f"{name} p{p}"] if len(plexes) > 1 else [x for x in table if x == name] or [
            x for x in table if re.fullmatch(re.escape(name) + r" \S+", x)]
        return table[found].sum(axis=1).to_numpy(float)

    values = {p: np.stack([channel(p, c) for c in range(channels)], 1) for p in plexes}
    ids = table["Majority protein IDs"].astype(str).str.split(";")
    return ([[accession(a) for a in m] for m in ids], values,
            (len(ids), int(ids.str[0].str.contains("ENTRAP").sum())))


def by_protein(tables, species, names):
    """One row per gene and tool. A group takes the gene of a member that FragPipe, then MaxQuant, lists.
    Of several groups of one gene the one with the most values stands for it, of equals the most intense."""
    listed = [{names.get(members[0], members[0]) for members in tables[t][0]} for t in TOOLS]
    out = {}
    for tool, (groups, values, _) in tables.items():
        rows, index = [], []
        for i, members in enumerate(groups):
            if any(NOT_SAMPLE.search(m) for m in members):
                continue
            kinds = {species[m] for m in members if m in species}
            if len(kinds) != 1 or kinds == {None}:
                continue
            genes = [names.get(m, m) for m in members]
            index.append((next((g for known in listed for g in genes if g in known), genes[0]), kinds.pop()))
            rows.append(i)
        signal = np.concatenate([np.nan_to_num(v[rows]) for v in values.values()], 1)
        measured = (signal > 0).sum(1)
        index = pd.Index(index, tupleize_cols=False)
        best = np.lexsort((-signal.sum(1), -measured))
        best = best[measured[best] > 0]
        keep = np.sort(best[~index[best].duplicated()])
        index = index[keep]
        out[tool] = {p: pd.DataFrame(v[rows][keep], index=index) for p, v in values.items()}
    return out


def mean(a, axis):
    n = np.isfinite(a).sum(axis)
    return np.where(n > 0, np.nansum(a, axis) / np.maximum(n, 1), np.nan)


def log2(values):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(values > 0, np.log2(values), np.nan)


def measure_amounts(values, background, amounts, compare):
    """One plex whose channels hold known amounts of the changed species."""
    used = [i for i, a in enumerate(amounts) if a]
    held = np.array([amounts[i] for i in used], float)
    truth = np.log2(held)
    y = log2(values[:, used])
    y = y - mean(y, 1)[:, None]
    y = y - np.nanmedian(y[background], 0)
    y = y - mean(y, 1)[:, None]
    levels = list(dict.fromkeys(held))
    channels = [np.flatnonzero(held == v) for v in levels]
    level = np.stack([mean(y[:, c], 1) for c in channels], 1)
    count = np.stack([np.isfinite(y[:, c]).sum(1) for c in channels], 1)
    pairs = [(levels.index(a), levels.index(b)) for a, b in compare]
    shift = np.stack([level[:, b] - level[:, a] for a, b in pairs], 1)
    if all(len(c) > 1 for c in channels):
        squares = sum(np.nansum((y[:, c] - level[:, [j]]) ** 2, 1) for j, c in enumerate(channels))
        free = np.maximum(count - 1, 0).sum(1)
        sd = np.sqrt(squares / np.maximum(free, 1))
        typical = np.median(sd[free > 0])
        sd = np.where(free > 0, sd, typical)
        width = np.stack([np.sqrt(1 / np.maximum(count[:, a], 1) + 1 / np.maximum(count[:, b], 1))
                          for a, b in pairs], 1)
        shift = shift / ((sd + typical)[:, None] * width)
    expected = np.where(np.isfinite(y), np.where(background[:, None], 0, truth), np.nan)
    expected = expected - mean(expected, 1)[:, None]
    size = np.nansum(expected ** 2, 1)
    slope = np.where(size > 0, np.nansum(y * expected, 1) / np.where(size > 0, size, 1), np.nan)
    return dict(quantified=(count > 0).all(1)[:, None], shift=np.nan_to_num(shift),
                error=np.sqrt(mean((y - expected) ** 2, 1))[:, None], kept=slope[:, None])


def measure_media(values, background, plexes):
    """Several plexes; amounts are comparable only between channels of one plex with the same medium."""
    shift, error, kept = [], [], []
    for plex, channels in plexes.items():
        y = log2(values[plex][:, :len(channels)])
        y = y - mean(y, 1)[:, None]
        y = y - np.nanmedian(y[background], 0)
        pairs = [sorted(((a, i), (b, j))) for i, (a, m) in enumerate(channels)
                 for j, (b, n) in enumerate(channels[:i]) if m == n and a and b and a != b]
        truth = np.array([np.log2(high / low) for (low, _), (high, _) in pairs])
        ratio = np.stack([y[:, j] - y[:, i] for (_, i), (_, j) in pairs], 1)
        shift.append(ratio)
        error.append(np.sqrt(np.mean((ratio - truth) ** 2, 1)))
        kept.append(ratio @ truth / (truth @ truth))
    error = np.stack(error, 1)
    return dict(quantified=np.isfinite(error), shift=np.nan_to_num(np.concatenate(shift, 1)),
                error=error, kept=np.stack(kept, 1))


def found(m, background, weight):
    total = 0.0
    size = weight[background].sum()
    for shift in m["shift"].T:
        null = np.abs(shift[background])
        order = np.argsort(-null, kind="stable")
        passed = np.cumsum(weight[background][order])
        null = null[order]
        for cut in CUTS:
            limit = null[min(np.searchsorted(passed, cut * size), len(null) - 1)]
            total += weight[~background & (shift > limit)].sum() / len(CUTS)
    return total


def weighted_median(x, weight):
    order = np.argsort(x)
    total = np.cumsum(weight[order])
    return x[order][min(np.searchsorted(total, total[-1] / 2), len(x) - 1)]


def error_ratio(a, b, background, weight):
    both = a["quantified"] & b["quantified"] & ~background[:, None]
    w = np.broadcast_to(weight[:, None], both.shape)[both]
    return np.log(weighted_median(a["error"][both], w) / weighted_median(b["error"][both], w))


def load(folder, design, seeds):
    plexes = {int(p): c for p, c in design["plexes"].items()} if "plexes" in design else {1: None}
    channels = design["channels"]
    tables = {s: andes_table(folder / "andes" / s, plexes, channels) for s in seeds}
    tables["FragPipe"] = fragpipe_table(folder / "fragpipe", plexes, channels)
    tables["MaxQuant"] = maxquant_table(folder / "maxquant", plexes, channels)
    proteins = by_protein(tables, *read_species(folder / "database.fasta", design))
    names = sorted(set().union(*(frame.index for t in proteins.values() for frame in t.values())))
    background = np.array([kind == BACKGROUND for _, kind in names])
    measures = {}
    for tool, frames in proteins.items():
        index = pd.Index(names, tupleize_cols=False)
        values = {p: f.reindex(index).to_numpy(float) for p, f in frames.items()}
        measures[tool] = (measure_media(values, background, plexes) if "plexes" in design else
                          measure_amounts(values[1], background, design["amounts"], design["compare"]))
    return names, background, measures, {t: v[2] for t, v in tables.items()}


def statistics(sets, weights, seeds):
    arms = (*seeds, *TOOLS)
    errors = np.array([[np.mean([error_ratio(m[s], m[t], b, w) for (_, b, m, _), w in zip(sets, weights)])
                        for t in TOOLS] for s in seeds])
    hits = np.array([sum(found(m[a], b, w) for (_, b, m, _), w in zip(sets, weights)) for a in arms])
    values = np.array([sum((w[:, None] * m[a]["quantified"]).sum() for (_, _, m, _), w in zip(sets, weights))
                       for a in arms])
    return errors, hits, values


def over(values, seeds):
    """log ratio of every seed (rows) to every tool (columns)."""
    return np.log(values[:len(seeds), None] / values[None, len(seeds):])


def score_block(task):
    block, designs, root, seeds, draws, number = task
    sets = [load(Path(root) / a["id"], designs[a["design"]], seeds) for a in block["acquisitions"]]
    names = sorted(set().union(*(s[0] for s in sets)))
    where = {n: i for i, n in enumerate(names)}
    at = [np.array([where[n] for n in s[0]]) for s in sets]
    rng = np.random.default_rng(number)

    def ratios(weight):
        e, f, q = statistics(sets, [weight[i] for i in at], seeds)
        return np.stack([e, over(f, seeds), over(q, seeds)]), (f, q)

    point, (hits, values) = ratios(np.ones(len(names)))
    resampled = [np.bincount(rng.integers(0, len(names), len(names)), minlength=len(names)).astype(float)
                 for _ in range(draws)]
    spread = np.array([ratios(w)[0].mean(1) for w in resampled])
    arms = (*seeds, *TOOLS)

    def typical(key, arm):
        per_set = []
        for _, b, m, _ in sets:
            use = m[arm]["quantified"] & ~b[:, None]
            per_set.append(np.nanmedian(m[arm][key][use]))
        return round(float(np.mean(per_set)), 4)

    own = {arm: dict(quantified=int(values[i]), found=round(float(hits[i]), 1), error=typical("error", arm),
                     kept=typical("kept", arm), groups=sum(s[3][arm][0] for s in sets),
                     entrapment_groups=sum(s[3][arm][1] for s in sets)) for i, arm in enumerate(arms)}
    return dict(name=block["name"], point=point, spread=spread, own=own)


def summary(point, spread):
    """`point`: log ratio per seed; `spread`: their mean in every resampling."""
    digits = lambda *logs: [round(float(np.exp(x)), 4) for x in logs]
    return dict(ratio=digits(point.mean())[0], seeds=digits(point.min(), point.max()),
                interval=digits(*np.quantile(spread, [0.025, 0.975])))


def report(blocks):
    measures = ("error", "found", "quantified")
    against = lambda point, spread: {t: {m: summary(point[i, :, j], spread[:, i, j]) for i, m in enumerate(measures)}
                                     for j, t in enumerate(TOOLS)}
    return dict(blocks=[dict(name=b["name"], tools=b["own"], andes_over=against(b["point"], b["spread"]))
                        for b in blocks],
                pooled=against(np.mean([b["point"] for b in blocks], 0), np.mean([b["spread"] for b in blocks], 0)))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("data", type=Path)
    parser.add_argument("--out", type=Path, default=Path("tmt_ratios_scored.json"))
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--processes", type=int, default=8)
    args = parser.parse_args()
    config = json.loads(CONFIG.read_text())
    tasks = [(b, config["designs"], str(args.data), config["seeds"], args.draws, i + 1)
             for i, b in enumerate(config["blocks"])]
    with Pool(args.processes) as pool:
        result = dict(seeds=config["seeds"], **report(pool.map(score_block, tasks, chunksize=1)))
    args.out.write_text(json.dumps(result, indent=1) + "\n")
    for b in [*result["blocks"], dict(name="all blocks", andes_over=result["pooled"])]:
        for tool, values in b["andes_over"].items():
            cells = (f"{m} {v['ratio']:.3f} (seeds {v['seeds'][0]:.3f}-{v['seeds'][1]:.3f}, "
                     f"95% {v['interval'][0]:.3f}-{v['interval'][1]:.3f})" for m, v in values.items())
            print(f"{b['name']:26} andes / {tool:9}", "; ".join(cells))


if __name__ == "__main__":
    main()
