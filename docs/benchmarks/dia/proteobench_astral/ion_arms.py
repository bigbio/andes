"""ion_arms.py <quant_dir> <dia_quant.parquet> <out_dir> [arm ...]: fragment-selection arms of the DIA
quantity, from the per-ion quantities of the pass-2 tables (schema 1.2).

Reads every run's pass-2 table (<quant_dir>/dia_pass2/xfer/<stem>.parquet, else
<quant_dir>/dia_pass2/<stem>.parquet), joins its target rows to the reported rows of
<dia_quant.parquet> (finalize's output) by (run, peptide, charge), and rebuilds the quantity of
every reported row under each arm:

  base      the six most intense predicted ions above background (finalize's quantity_frag;
            the script checks that it reproduces it)
  topK      the K most intense predicted ions
  xcorrK    the K ions with the highest median co-elution correlation over the precursor's
            reported runs
  xconsK    the K ions whose cross-run profile (log2 area less its median over the runs) is
            closest to the precursor's consensus profile (median absolute deviation)
  fmedK     the precursor's consensus profile itself, over the K most consistent ions, scaled by
            their summed median area (a fragment-level median ratio)
  xcc4      of the 8 ions with the highest median correlation, the 4 most consistent
  wcorrK    the K most intense predicted ions, each weighted by its median correlation (wcorr12sq:
            by its square)
  xcminK    the K ions with the highest minimum correlation over the reported runs
  thrTT     the ions with a median correlation of at least 0.TT (at least the best 3)

Each arm is normalised with finalize's rule (per-run factor 2^median of log2 quantity less the
precursor's mean, over the precursors quantified in every run) and written as
<out_dir>/<arm>.dia_quant.parquet, which andes_to_proteobench.py and score.py read. A quick
ProteoBench-like summary (median |log2(A/B) - expected| per species over precursors quantified in
at least 3 of 6 runs; log2(A/B) from the condition means of log2 quantity, the CV per condition) is
printed for each arm; the official numbers come from score.py.
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

EXPECTED = {"HUMAN": 0.0, "YEAST": 1.0, "ECOLI": -2.0}
NORMS = ("median", "none")
# Quantity window of these runs (apex ± 2 cycles, from the search logs).
WINDOW_CYCLES = 5
ION_COLS = ["quant_ion_area", "quant_ion_background", "quant_ion_corr"]


def pass2_path(qdir, stem):
    x = os.path.join(qdir, "dia_pass2", "xfer", stem + ".parquet")
    return x if os.path.exists(x) else os.path.join(qdir, "dia_pass2", stem + ".parquet")


def match_rows(d, rows):
    """The pass-2 target rows `d` of a run that finalize reported in `rows`: matched by
    (peptide, charge) and the pass-2 fragment quantity; the rows whose quantity finalize rebuilt
    (study ion choice) by (peptide, charge) and own or transferred row instead."""
    m = d.merge(rows[["peptide", "charge", "quantity_frag", "evidence_type"]], on=["peptide", "charge"], how="inner")
    same = m[np.isclose(m.quant_frag.fillna(-1), m.quantity_frag.fillna(-1), rtol=1e-9)].drop_duplicates(["peptide", "charge"])
    done = pd.MultiIndex.from_frame(same[["peptide", "charge"]])
    rest = m[~pd.MultiIndex.from_frame(m[["peptide", "charge"]]).isin(done)]
    xfer = rest["xfer"] > 0.5 if "xfer" in rest else np.zeros(len(rest), bool)
    rest = rest[xfer == (rest.evidence_type == "transfer")]
    return pd.concat([same, rest]).drop_duplicates(["peptide", "charge"])


def load_run(qdir, stem, rows):
    path = pass2_path(qdir, stem)
    cols = ["peptide", "charge", "decoy", "quant_frag"] + ION_COLS
    if "xfer" in pq.read_schema(path).names:
        cols.append("xfer")
    t = pq.read_table(path, columns=cols)
    t = t.filter(pa.compute.invert(t["decoy"]))
    return match_rows(t.to_pandas(), rows)


def species(proteins):
    tags = {s for s in EXPECTED if f"_{s}" in proteins}
    if "Cont_" in proteins or len(tags) != 1:
        return None
    return tags.pop()


def per_precursor(group_areas, group_corr, bg):
    """Arrays (runs x ions) of one precursor -> dict arm -> per-run quantity (np.nan if none)."""
    a = group_areas
    c = group_corr
    n_runs, n_ions = a.shape
    out = {}
    pos = a > 0
    out["base"] = np.where(pos[:, :6].any(1), np.where(pos[:, :6], a[:, :6], 0).sum(1), np.nan)
    for k in (3, 4, 8, 12):
        kk = min(k, n_ions)
        out[f"top{k}"] = np.where(pos[:, :kk].any(1), np.where(pos[:, :kk], a[:, :kk], 0).sum(1), np.nan)
    with np.errstate(all="ignore"):
        mc = np.nanmedian(np.where(np.isnan(a), np.nan, c), axis=0)
        la = np.where(pos, np.log2(np.where(pos, a, 1.0)), np.nan)
        prof = la - np.nanmedian(la, axis=0, keepdims=True)
        cons = np.nanmedian(prof, axis=1, keepdims=True)
        dev = np.nanmedian(np.abs(prof - cons), axis=0)
        npres = pos.sum(0)
    dev = np.where(npres >= 2, dev, np.inf)
    mc = np.where(np.isnan(mc), -np.inf, mc)
    for k in (3, 4, 6):
        sel = np.argsort(-mc, kind="stable")[:k]
        out[f"xcorr{k}"] = np.where(pos[:, sel].any(1), np.where(pos[:, sel], a[:, sel], 0).sum(1), np.nan)
        selc = np.argsort(dev, kind="stable")[:k]
        selc = selc[np.isfinite(dev[selc])]
        if len(selc) == 0:
            out[f"xcons{k}"] = out["base"]
            out[f"fmed{k}"] = out["base"]
            continue
        out[f"xcons{k}"] = np.where(pos[:, selc].any(1), np.where(pos[:, selc], a[:, selc], 0).sum(1), np.nan)
        with np.errstate(all="ignore"):
            m = np.nanmedian(prof[:, selc], axis=1)
            scale = np.nansum(2 ** np.nanmedian(la[:, selc], axis=0))
        out[f"fmed{k}"] = np.where(np.isnan(m), np.nan, 2 ** m * scale)
    cand = np.argsort(-mc, kind="stable")[:8]
    cand = cand[np.argsort(dev[cand], kind="stable")][:4]
    cand = cand[np.isfinite(dev[cand])]
    if len(cand):
        out["xcc4"] = np.where(pos[:, cand].any(1), np.where(pos[:, cand], a[:, cand], 0).sum(1), np.nan)
    else:
        out["xcc4"] = out["base"]
    def summed(sel):
        return np.where(pos[:, sel].any(1), np.where(pos[:, sel], a[:, sel], 0).sum(1), np.nan)

    def weighted(kk, w):
        v = np.where(pos[:, :kk].any(1), (np.where(pos[:, :kk], a[:, :kk], 0) * w).sum(1), np.nan)
        return np.where(v > 0, v, np.nan)

    for kk, name in ((min(8, n_ions), "wcorr8"), (n_ions, "wcorr12")):
        w = np.clip(np.where(np.isfinite(mc[:kk]), mc[:kk], 0), 0, 1)
        out[name] = weighted(kk, w)
        if name == "wcorr12":
            out["wcorr12sq"] = weighted(kk, w * w)
    for k in (8, 10):
        out[f"xcorr{k}"] = summed(np.argsort(-mc, kind="stable")[:k])
    with np.errstate(all="ignore"):
        cmin = np.nanmin(np.where(np.isnan(a), np.nan, c), axis=0)
    cmin = np.where(np.isnan(cmin), -np.inf, cmin)
    for k in (6, 8):
        out[f"xcmin{k}"] = summed(np.argsort(-cmin, kind="stable")[:k])
    for t in (0.5, 0.7):
        sel = np.flatnonzero(mc >= t)
        if len(sel) < 3:
            sel = np.argsort(-mc, kind="stable")[:3]
        out[f"thr{int(t * 10):02d}"] = summed(sel)
    xc8 = np.argsort(-mc, kind="stable")[:8]
    for lam in (0.5, 1.0, 2.0):
        adj = np.where(np.isnan(a), np.nan, np.maximum(a - lam * WINDOW_CYCLES * np.nan_to_num(bg), 0))
        pos2 = adj > 0
        for name, sel in (("base", np.arange(min(6, n_ions))), ("xcorr8", xc8)):
            v = np.where(pos2[:, sel], adj[:, sel], 0).sum(1)
            out[f"{name}_bg{lam:g}"] = np.where(v > 0, v, np.nan)
    return out


def half_sample_mode(x):
    """Half-sample mode (Bickel and Fruehwirth 2006) of a 1-D sample."""
    x = np.sort(np.asarray(x, dtype=float))
    while len(x) > 3:
        h = (len(x) + 1) // 2
        widths = x[h - 1:] - x[: len(x) - h + 1]
        i = int(np.argmin(widths))
        x = x[i : i + h]
    if len(x) == 3:
        return float(x[:2].mean() if x[1] - x[0] < x[2] - x[1] else x[1:].mean() if x[1] - x[0] > x[2] - x[1] else x[1])
    return float(x.mean())


def factors(d, col, runs, how="median"):
    w = d.pivot_table(index=["peptide", "charge"], columns="filename", values=col, aggfunc="first")
    if how == "none":
        return {r: 1.0 for r in runs}
    w = w.reindex(columns=runs)
    full = w[(w > 0).all(axis=1)].dropna()
    if full.empty:
        print(f"{col}: no precursor quantified in all {len(runs)} runs; not normalised", file=sys.stderr)
        return {r: 1.0 for r in runs}
    l = np.log2(full)
    dev = l.sub(l.mean(axis=1), axis=0)
    if how == "mode":
        return {r: float(2 ** half_sample_mode(dev[r].values)) for r in runs}
    return {r: float(2 ** dev[r].median()) for r in runs}


def quick(d, col, runs):
    w = d.pivot_table(index=["peptide", "charge", "species"], columns="filename", values=col, aggfunc="first")
    w = w.reindex(columns=runs)
    w = w[(w > 0).sum(axis=1) >= 3]
    a_runs = [r for r in runs if "_A_" in r]
    b_runs = [r for r in runs if "_B_" in r]
    lw = np.log2(w.where(w > 0))
    lr = lw[a_runs].mean(axis=1) - lw[b_runs].mean(axis=1)
    ok = lr.notna() & np.isfinite(lr)
    lr = lr[ok]
    sp = lr.index.get_level_values("species")
    eps = (lr - sp.map(EXPECTED)).abs()
    by = {s: float(eps[sp == s].median()) for s in EXPECTED}
    by.update({f"l{s[0]}": float(lr[sp == s].median()) for s in EXPECTED})
    cvs = [(w[c].std(axis=1) / w[c].mean(axis=1)) for c in (a_runs, b_runs)]
    cv = pd.concat(cvs).median()
    return len(lr), float(eps.median()), by, float(cv)


def main():
    qdir, src, out = sys.argv[1:4]
    only = set(sys.argv[4:])
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    rep["species"] = rep.proteins.map(species)
    parts = []
    for stem in runs:
        rows = rep[rep.filename == stem]
        m = load_run(qdir, stem, rows)
        miss = len(rows) - len(m)
        print(f"{stem}: {len(rows)} reported rows, {len(m)} joined to pass 2 ({miss} not joined)", flush=True)
        m["filename"] = stem
        parts.append(m[["filename", "peptide", "charge"] + ION_COLS])
    ions = pd.concat(parts, ignore_index=True)
    lens = ions.quant_ion_area.map(len)
    print(f"ions per row: {lens.value_counts().sort_index().to_dict()}", flush=True)
    run_ix = {r: i for i, r in enumerate(runs)}
    arms = {}
    for (pep, z), g in ions.groupby(["peptide", "charge"], sort=False):
        n_ions = max(len(v) for v in g.quant_ion_area)
        if n_ions == 0:
            continue
        a = np.full((len(runs), n_ions), np.nan)
        c = np.full((len(runs), n_ions), np.nan)
        b = np.full((len(runs), n_ions), np.nan)
        for r, ar, co, bg in zip(g.filename, g.quant_ion_area, g.quant_ion_corr, g.quant_ion_background):
            a[run_ix[r], : len(ar)] = ar
            c[run_ix[r], : len(co)] = co
            b[run_ix[r], : len(bg)] = bg
        present = ~np.isnan(a).all(1)
        res = per_precursor(a[present], c[present], b[present])
        rr = [runs[i] for i in np.flatnonzero(present)]
        for arm, v in res.items():
            if only and arm not in only and arm != "base":
                continue
            arms.setdefault(arm, []).extend(zip(rr, [pep] * len(rr), [z] * len(rr), v))
    for name in ("base", "xcorr8"):
        if name not in arms:
            continue
        got = pd.DataFrame(arms[name], columns=["filename", "peptide", "charge", "q"])
        chk = rep.merge(got, on=["filename", "peptide", "charge"], how="inner")
        rel = (chk.q / chk.quantity_frag - 1).abs()
        print(f"{name} reproduces quantity_frag: {int((rel < 1e-4).sum())} of {len(chk)} rows within 1e-4 "
              f"(median rel {rel.median():.2e})", flush=True)
    for arm, vals in arms.items():
        q = pd.DataFrame(vals, columns=["filename", "peptide", "charge", "q"])
        e = rep.drop(columns=["quantity", "quantity_normalized"]).merge(q, on=["filename", "peptide", "charge"], how="left")
        e["quantity"] = e.q.where(e.q > 0)
        e = e.drop(columns=["q"])
        keep = [c for c in rep.columns if c != "species"]
        for how in NORMS:
            f = factors(e, "quantity", runs, how)
            e["quantity_normalized"] = e.quantity / e.filename.map(f)
            n, med, by, cv = quick(e, "quantity_normalized", runs)
            name = arm if how == "median" else f"{arm}.{how}"
            print(f"{name:12s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  "
                  f"E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f}", flush=True)
            pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{name}.dia_quant.parquet"))
            if how == "median":
                own = e[e.evidence_type == "identified"]
                n, med, by, cv = quick(own, "quantity_normalized", runs)
                print(f"{name + '.own':12s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  "
                      f"E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f}", flush=True)


if __name__ == "__main__":
    main()
