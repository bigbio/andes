"""andes on a labelled design (`design: labelled` in datasets.json): the harness scores of
`xlq.evaluate` and the andes-specific checks of its per-channel tables, in one result file.

    python3 -m xlq.labelled --dataset label_fischer --data $XLBENCH_DATA \\
        --arm L:results/label/L/L:results/label/L/run.log \\
        --null N12:results/label/N12/N12 --search-only L_q01:results/label/L_q01/L \\
        --out results/xl_quant_label_fischer_andes.json

An arm is NAME:BASE[:LOG]. BASE is the path prefix of andes's outputs (`BASE.xl.csms.parquet`,
`BASE.xl.residue_pairs.tsv`, `BASE.xl.features.parquet`, `BASE.xl.residue_pairs.quant.parquet`);
LOG, optional, is andes's stderr, from which the elution-group line of xl-quant is read. A
relative path is taken under --data.

- `--arm`: a quantified search. Scored by the harness (`evaluate.score` on the feature table,
  its accepted site-resolved rows) and checked here: identifications per linker, channel status,
  ratios of every row, the retention-time shifts of the channels, the residue-pair table, the
  ratio SE against the replicate scatter, heavy channels that are not quantifiable, elution
  groups, entrapment.
- `--null`: a search for a form the samples do not hold (BS3-d12 here). Every identification and
  value of its second channel is false.
- `--search-only`: identifications only, for a search whose quantification had nothing to
  quantify (the default `--xl-fdr` on this design).

The design's runs, expected log2 ratios, entrapment marker (`entrapment`, a substring of the
entrapment proteins' accessions) and the `--xl-fdr` to compare at (`search.compare_xl_fdr`)
come from datasets.json.
"""
import argparse
import math
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from . import design, evaluate, metrics

Q_LEVELS = (0.01, 0.05, 0.1)
CLASSES = ("TT", "TD", "DD")
REPLICATES_PER_LEVEL = 3
# One elution peak spans about +-3 standard deviations, so matches of one peak lie within 6 of
# them; two matches of a peptide pair in one run more than SPLIT_SDS peak standard deviations
# apart (with no match between) are taken to be on different peaks, a margin that sparse MS2
# sampling of one peak's tails does not reach.
SPLIT_SDS = 10.0
# The share of the light channel's M+3 at the heavy channel's M-1 above which a d4 channel
# fails the M-1 test of `--label`'s classifier (`max_m1_ratio`), were the light not modelled.
M1_LIMIT = 0.3
# Averagine: elemental composition per 111.1254 Da of peptide (Senko et al., J Am Soc Mass
# Spectrom 1995) and the natural isotope abundances by nominal mass offset.
AVERAGINE_MASS = 111.1254
AVERAGINE = {"C": 4.9384, "H": 7.7583, "N": 1.3577, "O": 1.4773, "S": 0.0417}
ABUNDANCE = {"C": [0.9893, 0.0107], "H": [0.999885, 0.000115], "N": [0.99636, 0.00364],
             "O": [0.99757, 0.00038, 0.00205], "S": [0.9499, 0.0075, 0.0425, 0.0, 0.0001]}
PROTON = 1.007276
GROUP_LINE = re.compile(r"features closer than ([\d.]+) s on the aligned time scale are one group "
                        r"\(elution peak sd ([\d.]+) s, alignment sd ([\d.]+) s\)")
ANCHOR_LINE = re.compile(r"linear peptide anchors for the alignment: ([\d,]+) spectra of (\d+) runs searched, "
                         r"(\d+) to (\d+) anchors per run")


def r4(x):
    return None if x is None or not np.isfinite(x) else round(float(x), 4)


def spread(v):
    """Count, median, quartiles and range of `v` (its finite values)."""
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return {"n": 0, "median": None, "iqr": None, "range": None}
    return {"n": int(len(v)), "median": r4(np.median(v)),
            "iqr": [r4(np.quantile(v, 0.25)), r4(np.quantile(v, 0.75))], "range": [r4(v.min()), r4(v.max())]}


def under(base, data):
    p = Path(base)
    return p if p.is_absolute() else Path(data) / p


def parse_arm(spec, data):
    name, sep, rest = spec.partition(":")
    if not sep or not rest:
        sys.exit(f"{spec}: expected NAME:BASE[:LOG]")
    base, _, log = rest.partition(":")
    return name, under(base, data), (under(log, data) if log else None)


# Identification

def entrapment_side(proteins, marker):
    """A side of a match lies in the entrapment when every protein it names does."""
    names = [p for p in str(proteins).split(";") if p]
    return bool(names) and all(marker in p for p in names)


def identification(base, marker, compare_q=None):
    """Cross-link matches per linker and class, the ranks of the decoys, residue pairs and
    entrapment matches at the q-value limits; intra residue pairs also at `compare_q`."""
    csms = pd.read_parquet(f"{base}.xl.csms.parquet", columns=[
        "run", "crosslinker", "class", "link", "score", "q_value", "residue_pair_q",
        "alpha_proteins", "beta_proteins"])
    out = {"best_match_per_spectrum": {k: int(v) for k, v in csms["crosslinker"].value_counts().sort_index().items()}}
    intra = csms[csms["link"] == "intra"]

    def classes(df):
        return {c: int((df["class"] == c).sum()) for c in CLASSES}

    out["csm_intra"] = {"all": classes(intra), **{f"q{lim:g}": classes(intra[intra["q_value"] <= lim]) for lim in Q_LEVELS}}
    out["csm_by_link"] = {link: {f"q{lim:g}": classes(g[g["q_value"] <= lim]) for lim in Q_LEVELS}
                          for link, g in csms.groupby("link", sort=True)}
    per = {}
    ranked = intra.sort_values("score", ascending=False, kind="mergesort").reset_index(drop=True)
    for linker, g in intra.groupby("crosslinker", sort=True):
        ranks = [int(i) + 1 for i in ranked.index[(ranked["crosslinker"] == linker) & (ranked["class"] != "TT")]]
        per[linker] = {"all": classes(g),
                       **{f"q{lim:g}": classes(g[g["q_value"] <= lim]) for lim in Q_LEVELS},
                       "decoy_ranks_by_score": ranks}
    out["csm_intra_by_linker"] = per
    out["csm_intra_ranked"] = int(len(ranked))
    tt = csms[csms["class"] == "TT"]
    ent = tt.apply(lambda r: entrapment_side(r["alpha_proteins"], marker) or entrapment_side(r["beta_proteins"], marker),
                   axis=1) if len(tt) else pd.Series(dtype=bool)
    out["entrapment_csm"] = {f"q{lim:g}": {"tt": int((tt["q_value"] <= lim).sum()),
                                           "entrapment": int(((tt["q_value"] <= lim) & ent).sum())}
                             for lim in Q_LEVELS}
    rp = pd.read_csv(f"{base}.xl.residue_pairs.tsv", sep="\t", usecols=["residue_pair", "class", "link", "q_value"],
                     na_values=["NA"])
    rp_intra = rp[rp["link"] == "intra"]
    rp_tt = rp_intra[rp_intra["class"] == "TT"]
    out["residue_pair_intra"] = {"all": classes(rp_intra),
                                 **{f"q{lim:g}": classes(rp_intra[rp_intra["q_value"] <= lim]) for lim in Q_LEVELS},
                                 "lowest_q": r4(rp_tt["q_value"].min()) if len(rp_tt) else None}
    if compare_q is not None:
        out["residue_pair_intra"][f"q{compare_q:g}"] = classes(rp_intra[rp_intra["q_value"] <= compare_q])
    rp_ent = rp[rp["class"] == "TT"]
    is_ent = rp_ent["residue_pair"].map(lambda k: any(entrapment_side(s.rsplit(":", 1)[0], marker)
                                                       for s in str(k).split(" -- ")))
    out["entrapment_residue_pair"] = {f"q{lim:g}": {"tt": int((rp_ent["q_value"] <= lim).sum()),
                                                    "entrapment": int(((rp_ent["q_value"] <= lim) & is_ent).sum())}
                                      for lim in Q_LEVELS}
    return out


# Quantification

def metadata(path):
    md = pq.ParquetFile(path).metadata.metadata or {}
    return {k.decode(): v.decode() for k, v in md.items() if k.startswith(b"andes.")}


def channel_shifts(text):
    rows = []
    for line in filter(None, text.splitlines()):
        run, label, shift, links, level = line.split("\t")
        rows.append({"run": run, "label": label, "shift_s": r4(float(shift)), "links": int(links), "level": level})
    return rows


def features(base, dataset):
    """The feature table with the runs named as in the design, its level and replicate, and the
    file's andes metadata."""
    path = f"{base}.xl.features.parquet"
    df = pd.read_parquet(path)
    df, dropped = design.match_runs(df, dataset)
    if dropped:
        sys.exit(f"{path}: runs not in the design: {dropped}")
    level = {r["run"]: r["level"] for r in dataset["runs"]}
    rep = {r["run"]: r.get("replicate", r["run"]) for r in dataset["runs"]}
    return df.assign(level=df["run"].map(level), replicate=df["run"].map(rep)), metadata(path), level, rep


def wide(df, ref, other):
    """One row per (precursor, run) with the two channels' columns side by side."""
    cols = ["precursor", "run", "level", "replicate", "residue_pair", "protein_pair", "residue_pair_q", "site_resolved",
            "elution_group_key", "charge", "mono_mz"]
    a = df[df["channel"] == ref].set_index(["precursor", "run"])
    b = df[df["channel"] == other].set_index(["precursor", "run"])
    keep = ["channel_status", "quantity", "quantity_se", "accepted", "apex_rt_s", "scan", "csm_score", "n_csms"]
    w = a[[c for c in cols if c not in ("precursor", "run")]].join(a[keep].add_suffix("_1")).join(
        b[keep + ["log2_ratio", "log2_ratio_se", "rt_shift_s", "rt_shift_level", "mono_mz"]].rename(
            columns={"mono_mz": "mono_mz_2"}).rename(columns={k: f"{k}_2" for k in keep}), how="outer")
    return w.reset_index()


def channel_counts(w):
    """Rows of the wide table with a value in both channels (identified or not quantifiable),
    rows with both channels identified (what a ratio needs), and the shift level of the
    identified heavy channels."""
    st1, st2 = w["channel_status_1"].fillna("none"), w["channel_status_2"].fillna("none")
    return {"rows_both_channels_with_value": int(((st1 != "none") & (st2 != "none")).sum()),
            "rows_both_channels_identified": int(((st1 == "identified") & (st2 == "identified")).sum()),
            "rt_shift_level": {k: int(v) for k, v in w.loc[st2 == "identified", "rt_shift_level"].fillna("null")
                               .value_counts().sort_index().items()}}


def ratio_table(w, rows):
    return w.loc[rows, ["run", "log2_ratio"]]


def se_calibration(w, rows, level_of):
    """For the precursors with a ratio in every replicate run of a level, the SD of those ratios
    against the median SE the fit reports for them."""
    sub = w.loc[rows & w["log2_ratio"].notna() & w["log2_ratio_se"].notna()]
    per = []
    for (prec, lvl), g in sub.groupby(["precursor", "level"]):
        if g["run"].nunique() < REPLICATES_PER_LEVEL:
            continue
        sd = float(np.std(g["log2_ratio"], ddof=1))
        se = float(np.median(g["log2_ratio_se"]))
        per.append((lvl, sd, se))
    if not per:
        return {"precursor_levels": 0}
    lv, sd, se = (np.array(x, float) for x in zip(*per))
    ratio = sd / se
    return {"precursor_levels": int(len(per)),
            "per_level": {f"{v:g}": int((lv == v).sum()) for v in sorted(set(level_of.values()))},
            "replicate_sd": spread(sd), "reported_se": spread(se), "sd_over_se": spread(ratio),
            "pooled_sd_over_median_se": r4(math.sqrt(float(np.mean(sd ** 2))) / float(np.median(se)))}


def isotope_shares(mass, offsets=(3, 4)):
    """The averagine envelope of a neutral mass: the abundance at each of `offsets` (nominal
    isotope offsets) over the monoisotopic abundance."""
    scale = mass / AVERAGINE_MASS
    dist = np.array([1.0])
    for el, per in AVERAGINE.items():
        n = int(round(per * scale))
        base = np.array(ABUNDANCE[el])
        acc = np.array([1.0])
        power = base
        while n:
            if n & 1:
                acc = np.convolve(acc, power)[:8]
            power = np.convolve(power, power)[:8]
            n >>= 1
        dist = np.convolve(dist, acc)[:8]
    return {k: float(dist[k] / dist[0]) for k in offsets}


def overlap(w, labels):
    """The heavy channels that are not quantifiable, and whether the light channel's envelope
    under them explains it.

    With a d4 form the heavy monoisotope lies on the light M+4 and the heavy M-1 on the light
    M+3, a few ppm apart. The joint fit models both channels; were it not to, the light M+3
    would load the heavy M-1 by (light / heavy) x M+3/M0 of the light envelope, and above
    `M1_LIMIT` the channel would fail the M-1 test. This load is computed for every heavy
    channel with both quantities, from the averagine envelope of the light precursor, and for
    every heavy channel at the design's ratio (the light quantity is null where the light
    channel has no identification, but the fit still models it)."""
    st2 = w["channel_status_2"].fillna("none")
    st1 = w["channel_status_1"].fillna("none")
    heavy = w[st2 != "none"].copy()
    heavy["nq"] = heavy["channel_status_2"] == "not_quantifiable"
    out = {"heavy_identified": int(len(heavy)), "heavy_not_quantifiable": int(heavy["nq"].sum()),
           "light_identified": int((st1 != "none").sum()),
           "light_not_quantifiable": int((st1 == "not_quantifiable").sum()),
           "heavy_not_quantifiable_by_level": {f"{lvl:g}": {"heavy": int(len(g)), "not_quantifiable": int(g["nq"].sum())}
                                               for lvl, g in heavy.groupby("level")},
           "heavy_not_quantifiable_light_identified": int((heavy["nq"] & (heavy["channel_status_1"].notna())).sum())}
    q1, q2 = heavy["quantity_1"].astype(float), heavy["quantity_2"].astype(float)
    ok = (q1 > 0) & (q2 > 0)
    mass = (heavy["mono_mz"].astype(float) - PROTON) * heavy["charge"].astype(float)
    shares = mass.map(lambda m: isotope_shares(m)[3])
    load = (q1 / q2) * shares
    out["light_m3_load_on_heavy_m1"] = {
        "with_both_quantities": int(ok.sum()),
        "not_quantifiable": spread(load[ok & heavy["nq"]]),
        "identified": spread(load[ok & ~heavy["nq"]]),
        "limit": M1_LIMIT,
        "above_limit": {"heavy": int((ok & (load > M1_LIMIT)).sum()),
                        "not_quantifiable": int((ok & (load > M1_LIMIT) & heavy["nq"]).sum())},
        "at_or_below_limit": {"heavy": int((ok & (load <= M1_LIMIT)).sum()),
                              "not_quantifiable": int((ok & (load <= M1_LIMIT) & heavy["nq"]).sum())},
    }
    nominal = (2.0 ** -heavy["level"].astype(float)) * shares
    out["light_m3_load_on_heavy_m1_at_design_ratio"] = {
        "not_quantifiable": spread(nominal[heavy["nq"]]),
        "identified": spread(nominal[~heavy["nq"]]),
        "above_limit": {"heavy": int((nominal > M1_LIMIT).sum()),
                        "not_quantifiable": int(((nominal > M1_LIMIT) & heavy["nq"]).sum())},
        "at_or_below_limit": {"heavy": int((nominal <= M1_LIMIT).sum()),
                              "not_quantifiable": int(((nominal <= M1_LIMIT) & heavy["nq"]).sum())},
    }
    out["light_m3_over_m0"] = spread(shares)
    out["heavy_m0_ppm_from_light_m4"] = spread(ppm_heavy_vs_light_m4(heavy))
    out["labels"] = labels
    return out


def ppm_heavy_vs_light_m4(heavy):
    """The distance of the heavy monoisotope from the light M+4 (13C spacing), in ppm."""
    m4 = heavy["mono_mz"].astype(float) + 4 * 1.0033548378 / heavy["charge"].astype(float)
    return (heavy["mono_mz_2"].astype(float) - m4) / m4 * 1e6


def single_linkage(times, gap):
    """Cluster sorted times where neighbours are at most `gap` apart; the cluster of each."""
    order = np.argsort(times)
    ids = np.empty(len(times), int)
    c = 0
    for k, i in enumerate(order):
        if k and times[i] - times[order[k - 1]] > gap:
            c += 1
        ids[i] = c
    return ids


def theil_sen(x, y):
    slopes = [(y[j] - y[i]) / (x[j] - x[i]) for i in range(len(x)) for j in range(i + 1, len(x)) if x[j] != x[i]]
    if not slopes:
        return None
    s = float(np.median(slopes))
    return s, float(np.median(y - s * x))


def groups(df, base, log, shifts, xl_fdr):
    """Elution groups: how far the gap that joins features reaches, and what it joins.

    - From the log: the gap, the elution-peak and alignment SDs it is made of, and the linear
      anchors per run.
    - `apex_from_anchor`: each identified channel's apex (on channel 1's time) against the
      anchor of its group in its run.
    - `matches_per_group`: the accepted matches of each quantified ion, clustered per run on
      channel 1's time (neighbours more than SPLIT_SDS peak SDs apart are separate peaks),
      each cluster assigned to the group of its ion whose anchor is nearest. A group holding
      two clusters of one run joins two peaks; when their matches name different sites it
      joins site isomers.
    - `alignment_from_cross_links`: per run, a robust line from the reference run's apexes of
      the site-resolved ions to this run's, and the robust SD of the residuals, against the
      alignment SD that sets the gap."""
    out = {}
    if log is not None and Path(log).exists():
        text = Path(log).read_text(encoding="utf-8", errors="replace")
        m = GROUP_LINE.search(text)
        if m:
            out["gap_s"], out["peak_sd_s"], out["alignment_sd_s"] = (float(x) for x in m.groups())
        a = ANCHOR_LINE.search(text)
        if a:
            out["linear_anchors_per_run"] = [int(a.group(3)), int(a.group(4))]
    peak_sd = out.get("peak_sd_s")
    ident = df[df["channel_status"].notna()].copy()
    shift = ident["rt_shift_s"].where(ident["channel"] != 1, 0.0).fillna(0.0)
    ident["t1"] = ident["apex_rt_s"] - shift
    dev = (ident["t1"] - ident["anchor_rt_s"]).abs()
    out["apex_from_anchor_abs_s"] = spread(dev)
    if peak_sd:
        lim = SPLIT_SDS * peak_sd
        out["apex_from_anchor_beyond_split"] = {"split_s": r4(lim), "features": int((dev > lim).sum()),
                                                "groups": int(ident.loc[dev > lim, "elution_group_key"].nunique())}
    sites = df.groupby("elution_group_key")["site_candidates"].first().map(lambda s: len(str(s).split(" | ")))
    out["groups"] = int(df["elution_group_key"].nunique())
    out["groups_site_resolved"] = int(df.groupby("elution_group_key")["site_resolved"].first().sum())
    out["groups_with_several_site_candidates"] = int((sites > 1).sum())
    pairs = df.assign(pp=df["alpha_peptidoform"] + "|" + df["beta_peptidoform"]).groupby("pp")["elution_group_key"].nunique()
    out["peptide_pairs"] = int(len(pairs))
    out["peptide_pairs_with_several_groups"] = int((pairs > 1).sum())
    if peak_sd:
        out["matches_per_group"] = cluster_matches(df, base, shifts, xl_fdr, SPLIT_SDS * peak_sd)
    out["alignment_from_cross_links"] = alignment_check(ident)
    return out


def cluster_matches(df, base, shifts, xl_fdr, gap):
    csms = pd.read_parquet(f"{base}.xl.csms.parquet", columns=[
        "run", "crosslinker", "class", "q_value", "residue_pair_q", "rt_s", "charge", "mono_mz",
        "alpha_peptidoform", "beta_peptidoform", "residue_pair"])
    csms = csms[(csms["class"] == "TT") & (csms["q_value"] <= xl_fdr) & (csms["residue_pair_q"] <= xl_fdr)]
    ions = df.drop_duplicates(["precursor", "run", "channel"])[
        ["run", "channel", "label", "charge", "mono_mz", "alpha_peptidoform", "beta_peptidoform", "elution_group_key",
         "anchor_rt_s", "precursor"]]
    ions = ions.assign(pp=[" | ".join(sorted((a, b))) for a, b in zip(ions["alpha_peptidoform"], ions["beta_peptidoform"])])
    csms = csms.assign(pp=[" | ".join(sorted((a, b))) for a, b in zip(csms["alpha_peptidoform"], csms["beta_peptidoform"])])
    shift_of = {(s["run"], s["label"]): s["shift_s"] for s in shifts}
    run_key = {design.run_key(r): r for r in df["run"].unique()}
    csms["run"] = csms["run"].map(lambda r: run_key.get(design.run_key(r)))
    csms = csms[csms["run"].notna()]
    lab_ion = ions.drop_duplicates(["pp", "label", "charge"])[["pp", "label", "charge", "mono_mz"]]
    m = csms.merge(lab_ion, left_on=["pp", "crosslinker", "charge"], right_on=["pp", "label", "charge"],
                   suffixes=("", "_ion"))
    m = m[((m["mono_mz"] - m["mono_mz_ion"]).abs() / m["mono_mz_ion"] * 1e6) <= 10.0]
    m = m.assign(t1=m["rt_s"] - [shift_of.get((r, lab), 0.0) for r, lab in zip(m["run"], m["crosslinker"])])
    anchors = ions.drop_duplicates(["pp", "run", "elution_group_key", "charge"])[
        ["pp", "run", "charge", "elution_group_key", "anchor_rt_s"]]
    merged_peaks, merged_sites, held = set(), set(), 0
    split_pairs = set()
    per_cluster = []
    for (pp, run), g in m.groupby(["pp", "run"]):
        ids = single_linkage(g["t1"].to_numpy(), gap)
        if ids.max() > 0:
            split_pairs.add(pp)
        cand = anchors[(anchors["pp"] == pp) & (anchors["run"] == run)]
        if cand.empty:
            continue
        for c in range(ids.max() + 1):
            sub = g[ids == c]
            t = float(np.median(sub["t1"]))
            near = cand.iloc[int(np.argmin((cand["anchor_rt_s"] - t).abs().to_numpy()))]
            per_cluster.append((near["elution_group_key"], run, c, tuple(sorted(set(sub["residue_pair"])))))
    pc = pd.DataFrame(per_cluster, columns=["group", "run", "cluster", "sites"])
    for (grp, run), g in pc.groupby(["group", "run"]):
        if len(g) > 1:
            held += 1
            merged_peaks.add(grp)
            if len(set(s for t in g["sites"] for s in t)) > 1 and len(set(g["sites"])) > 1:
                merged_sites.add(grp)
    return {"split_s": r4(gap), "matches": int(len(m)), "peptide_pairs_with_matches_on_separate_peaks": len(split_pairs),
            "group_runs_holding_separate_peaks": held, "groups_holding_separate_peaks": len(merged_peaks),
            "groups_holding_separate_peaks_of_different_sites": len(merged_sites),
            "groups_holding_separate_peaks_names": sorted(merged_peaks)}


def alignment_check(ident):
    res = ident[ident["site_resolved"]].groupby(["elution_group_key", "charge", "run"])["t1"].median().unstack("run")
    if res.empty:
        return None
    ref = res.notna().sum().idxmax()
    out = {"reference_run": ref, "runs": {}}
    sds = []
    for run in res.columns:
        if run == ref:
            continue
        both = res[[ref, run]].dropna()
        if len(both) < 3:
            out["runs"][run] = {"ions": int(len(both))}
            continue
        x, y = both[ref].to_numpy(), both[run].to_numpy()
        fit = theil_sen(x, y)
        if fit is None:
            out["runs"][run] = {"ions": int(len(both)), "fit": None}
            continue
        slope, icpt = fit
        resid = y - (slope * x + icpt)
        sd = 1.4826 * float(np.median(np.abs(resid - np.median(resid))))
        sds.append(sd)
        out["runs"][run] = {"ions": int(len(both)), "slope": r4(slope), "intercept_s": r4(icpt),
                            "residual_robust_sd_s": r4(sd), "residual_abs_max_s": r4(np.abs(resid).max())}
    out["median_residual_robust_sd_s"] = r4(np.median(sds)) if sds else None
    out["per_run_sd_s"] = r4(np.median(sds) / math.sqrt(2)) if sds else None
    return out


def quantification(base, log, dataset, ref, other, compare_q):
    df, md, level_of, rep_of = features(base, dataset)
    labels = dict(line.split(": ", 1) for line in md.get("andes.xl_features.channels", "").splitlines() if line)
    labels = {int(k): v for k, v in labels.items()}
    shifts = channel_shifts(md.get("andes.xl_features.channel_shifts", ""))
    w = wide(df, ref, other)
    counts = channel_counts(w)
    acc = w["accepted_1"].fillna(False).astype(bool) & w["accepted_2"].fillna(False).astype(bool)
    has = w["log2_ratio"].notna()
    out = {
        "labels": {str(k): v for k, v in labels.items()},
        "rows": int(len(w)),
        "rows_by_level": {f"{k:g}": int(v) for k, v in w.groupby("level").size().items()},
        "rows_both_channels_with_value": counts["rows_both_channels_with_value"],
        "rows_both_channels_identified": counts["rows_both_channels_identified"],
        "channel_status": {labels.get(c, str(c)): {s: int(n) for s, n in df[df["channel"] == c]["channel_status"]
                                                   .fillna("none").value_counts().sort_index().items()}
                           for c in (ref, other)},
        "channel_status_by_level": {labels.get(c, str(c)): {f"{lvl:g}": {s: int(n) for s, n in g["channel_status"].fillna(
            "none").value_counts().sort_index().items()} for lvl, g in df[df["channel"] == c].groupby("level")}
            for c in (ref, other)},
        "accepted_values": {labels.get(c, str(c)): int((df["accepted"] & (df["channel"] == c)).sum()) for c in (ref, other)},
        "ratios": {"all": int(has.sum()), "accepted": int((has & acc).sum()),
                   "accepted_site_resolved": int((has & acc & w["site_resolved"]).sum())},
        "ratio_levels_accepted": metrics.ratio_levels(ratio_table(w, has & acc), level_of, rep_of),
        "ratio_levels_all": metrics.ratio_levels(ratio_table(w, has), level_of, rep_of),
        "rt_shift_level": counts["rt_shift_level"],
        "rt_shift_ion_s": spread(w.loc[w["rt_shift_level"] == "ion", "rt_shift_s"]),
        "rt_shift_ion_with_ratio_s": spread(w.loc[(w["rt_shift_level"] == "ion") & has, "rt_shift_s"]),
        "rt_shift_level_of_ratios": {k: int(v) for k, v in w.loc[has, "rt_shift_level"].value_counts().sort_index().items()},
        "channel_shifts": shifts,
        "se_calibration_accepted": se_calibration(w, has & acc, level_of),
        "se_calibration_all": se_calibration(w, has, level_of),
        "overlap": overlap(w, {str(k): v for k, v in labels.items()}),
        "residue_pairs_accepted": int(df.loc[df["accepted"], "residue_pair"].nunique()),
        "residue_pairs_accepted_per_run": per_level_runs(df[df["accepted"]], level_of, rep_of),
        "residue_pairs_with_accepted_ratio_per_run": per_level_runs(w[has & acc], level_of, rep_of),
        "residue_pairs_with_accepted_ratio": int(w.loc[has & acc, "residue_pair"].nunique()),
        "residue_pairs_with_ratio": int(w.loc[has, "residue_pair"].nunique()),
    }
    marker = dataset.get("entrapment")
    if marker:
        ent = df["protein_pair"].str.contains(marker, regex=False)
        out["entrapment_features"] = {"accepted": int(df["accepted"].sum()),
                                      "accepted_entrapment": int((df["accepted"] & ent).sum()),
                                      "residue_pairs": int(df.loc[df["accepted"], "residue_pair"].nunique()),
                                      "residue_pairs_entrapment": int(df.loc[df["accepted"] & ent, "residue_pair"].nunique())}
    if compare_q is not None:
        lim = w["residue_pair_q"] <= compare_q
        out["at_compare_xl_fdr"] = {
            "xl_fdr": compare_q,
            "residue_pairs": int(w.loc[lim, "residue_pair"].nunique()),
            "residue_pairs_accepted": int(df.loc[df["accepted"] & (df["residue_pair_q"] <= compare_q), "residue_pair"].nunique()),
            "residue_pairs_with_accepted_ratio": int(w.loc[lim & has & acc, "residue_pair"].nunique()),
            "accepted_values": int((df["accepted"] & (df["residue_pair_q"] <= compare_q)).sum()),
            "ratios_accepted": int((lim & has & acc).sum()),
            "ratio_levels_accepted": metrics.ratio_levels(ratio_table(w, lim & has & acc), level_of, rep_of),
        }
    out["residue_pair_table"] = residue_pair_table(base, dataset, labels, ref, other, level_of, rep_of)
    xl_fdr = dataset["search"]["xl_fdr"]
    out["elution_groups"] = groups(df, base, log, shifts, xl_fdr)
    return out


def per_level_runs(rows, level_of, rep_of):
    """Distinct residue pairs of `rows` per run, by level and replicate."""
    n = rows.groupby("run")["residue_pair"].nunique()
    return {f"{lvl:g}": {str(rep_of[r]): int(n.get(r, 0)) for r in sorted(level_of, key=lambda x: str(rep_of[x]))
                         if level_of[r] == lvl} for lvl in sorted(set(level_of.values()))}


def residue_pair_table(base, dataset, labels, ref, other, level_of, rep_of):
    """log2 of the two labels' quantities of a residue pair in a run, from
    `<base>.xl.residue_pairs.quant.parquet`. Each label sums the charges in which it was
    identified, so the quotient can compare different charges (DOCS.md); `same_values` keeps
    the residue pairs and runs whose two labels rest on the same number of values."""
    rp = pd.read_parquet(f"{base}.xl.residue_pairs.quant.parquet")
    rp, _ = design.match_runs(rp, dataset)
    a = rp[rp["label"] == labels[ref]].set_index(["residue_pair", "run"])
    b = rp[rp["label"] == labels[other]].set_index(["residue_pair", "run"])
    j = a[["quantity", "n_values"]].join(b[["quantity", "n_values"]], lsuffix="_1", rsuffix="_2", how="inner")
    j = j[(j["quantity_1"] > 0) & (j["quantity_2"] > 0)].reset_index()
    j["log2_ratio"] = np.log2(j["quantity_2"] / j["quantity_1"])
    same = j["n_values_1"] == j["n_values_2"]
    return {"values": int(len(j)), "residue_pairs": int(j["residue_pair"].nunique()),
            "all": metrics.ratio_levels(j[["run", "log2_ratio"]], level_of, rep_of),
            "same_values": dict(metrics.ratio_levels(j.loc[same, ["run", "log2_ratio"]], level_of, rep_of),
                                values=int(same.sum()))}


def null_arm(base, dataset, ref, other):
    """A form the samples do not hold: its identifications, channel values and ratios."""
    df, md, level_of, rep_of = features(base, dataset)
    labels = {int(k): v for k, v in (line.split(": ", 1) for line in
                                     md.get("andes.xl_features.channels", "").splitlines() if line)}
    w = wide(df, ref, other)
    ch2 = df[df["channel"] == other]
    has = w["log2_ratio"].notna()
    return {"labels": {str(k): v for k, v in labels.items()},
            "rows": int(len(w)),
            "channel_status": {labels.get(c, str(c)): {s: int(n) for s, n in df[df["channel"] == c]["channel_status"]
                                                       .fillna("none").value_counts().sort_index().items()}
                               for c in (ref, other)},
            "null_channel_identified": int(ch2["channel_status"].notna().sum()),
            "null_channel_accepted": int(ch2["accepted"].sum()),
            "ratios": spread(w.loc[has, "log2_ratio"]),
            "channel_shifts": channel_shifts(md.get("andes.xl_features.channel_shifts", "")),
            "accepted_values": int(df["accepted"].sum()),
            "residue_pairs_accepted": int(df.loc[df["accepted"], "residue_pair"].nunique())}


def harness(base, dataset, data):
    path = Path(f"{base}.xl.features.parquet")
    df, counts = evaluate.read_arm("table", path, dataset, data)
    df, dropped = design.match_runs(df, dataset)
    return {"kind": "table", "file": path.name, "sha256": evaluate.sha256(path), "read": counts,
            "runs_dropped": dropped, "own": evaluate.score(df, dataset, data, "median-polish")}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--data", required=True, help="the benchmark data directory ($XLBENCH_DATA)")
    ap.add_argument("--manifest", default=str(design.HERE / "datasets.json"))
    ap.add_argument("--arm", action="append", default=[], help="NAME:BASE[:LOG], a quantified search")
    ap.add_argument("--null", action="append", default=[], help="NAME:BASE[:LOG], a search for a form the samples lack")
    ap.add_argument("--search-only", action="append", default=[], help="NAME:BASE, identifications only")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    dataset = design.load(a.dataset, a.manifest)
    if dataset["design"] != "labelled":
        sys.exit(f"{a.dataset}: not a labelled design")
    ref, other = dataset["reference_channel"], dataset["ratio_channel"]
    marker = dataset.get("entrapment", "")
    compare_q = dataset.get("search", {}).get("compare_xl_fdr")
    result = {"dataset": a.dataset, "design": "labelled", "published": dataset.get("published"), "arms": {},
              "null": {}, "search_only": {}}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for spec in a.arm:
            name, base, log = parse_arm(spec, a.data)
            result["arms"][name] = {"identification": identification(base, marker, compare_q),
                                    "harness": harness(base, dataset, a.data),
                                    "quantification": quantification(base, log, dataset, ref, other, compare_q)}
        for spec in a.null:
            name, base, _ = parse_arm(spec, a.data)
            result["null"][name] = {"identification": identification(base, marker, compare_q),
                                    "quantification": null_arm(base, dataset, ref, other)}
        for spec in a.search_only:
            name, base, _ = parse_arm(spec, a.data)
            feat = Path(f"{base}.xl.features.parquet")
            accepted = int(pd.read_parquet(feat, columns=["accepted"])["accepted"].sum()) if feat.exists() else None
            result["search_only"][name] = {"identification": identification(base, marker, compare_q), "accepted_values": accepted}
    evaluate.write_json(a.out, result)


if __name__ == "__main__":
    main()
