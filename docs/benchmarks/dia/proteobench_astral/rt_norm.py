"""rt_norm.py <quant_dir> <arm.dia_quant.parquet> <out_dir>: retention-time-dependent normalisation
of an arm's quantities.

Each reported row gets its apex RT in its run (p2_rtstar of the run's pass-2 table, joined by
peptide, charge and quantity_frag). Over the precursors quantified in every run, a run's deviation
is log2 quantity less the precursor's mean over the runs. With B bins, a run's factor is the median
deviation in each of B equal-count RT bins, linearly interpolated between bin centres (constant
beyond the outer ones); B = 1 is finalize's median-level rule.

  med B   bins over the precursor's median apex RT over the runs
  own B   bins over the row's own apex RT in each run
  cv      own, with B chosen from the data: the precursors quantified in every run are split in
          two halves by a hash of the peptide; for each candidate B the factors of one half are
          scored on the other (median |deviation - factor|, both directions, all runs) and the
          smallest score wins

Prints the quick score of ion_arms.py per arm.
"""
import os
import sys
import zlib

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import match_rows, pass2_path, quick, species  # noqa: E402

def bin_candidates(limit):
    """1, then each about 1.6 times the previous, while every bin holds 20 precursors (finalize)."""
    out = [1]
    while True:
        nxt = max(out[-1] + 1, int(np.floor(out[-1] * 1.6 + 0.5)))
        if nxt * 20 > limit:
            return out
        out.append(nxt)


def rts(qdir, stem, rows):
    path = pass2_path(qdir, stem)
    cols = ["peptide", "charge", "decoy", "quant_frag", "p2_rtstar"]
    if "xfer" in pq.read_schema(path).names:
        cols.append("xfer")
    t = pq.read_table(path, columns=cols)
    t = t.filter(pc.invert(t["decoy"])).to_pandas()
    return match_rows(t, rows)[["peptide", "charge", "p2_rtstar"]]


def curve(rt, dev, b):
    """Bin centres and median deviations of b equal-count bins of rt, over the precursors with
    both an rt and a deviation (at most one bin per precursor). Without an rt: the median
    deviation as a level; without any deviation: 0."""
    ok = np.isfinite(rt) & np.isfinite(dev)
    if not ok.any():
        d = dev[np.isfinite(dev)]
        return np.array([0.0]), np.array([float(np.median(d)) if len(d) else 0.0])
    rt, dev = rt[ok], dev[ok]
    o = np.argsort(rt, kind="stable")
    parts = np.array_split(o, min(b, len(o)))
    return np.array([rt[p].mean() for p in parts]), np.array([np.median(dev[p]) for p in parts])


def apply(c, x):
    centres, f = c
    return np.interp(x, centres, f) if len(f) > 1 else np.full(len(x), f[0])


def main():
    qdir, src, out = sys.argv[1:4]
    arm = sys.argv[4] if len(sys.argv) > 4 else "frag"
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    if arm == "ms1":
        rep["quantity"] = rep.quantity_ms1
    elif arm == "fragset":
        rep["quantity"] = rep.quantity.where(rep.quantity_ms1 > 0)
    elif arm.startswith("geoP"):
        w = float(arm[4:])
        both = (rep.quantity > 0) & (rep.quantity_ms1 > 0)
        has = rep.quantity > 0
        g = pd.DataFrame({"k": rep.peptide + "/" + rep.charge.astype(str), "bad": has & ~both})
        frag_only = g.groupby("k").bad.transform("any").values
        geo = rep.quantity ** (1 - w) * rep.quantity_ms1.where(both) ** w
        rep["quantity"] = np.where(frag_only, rep.quantity, geo)
        print(f"rows of precursors with MS1 in every reported run: {int((~frag_only).sum())} of {len(rep)}", flush=True)
    elif arm.startswith("geo"):
        w = float(arm[3:] or 0.5)
        ok = (rep.quantity > 0) & (rep.quantity_ms1 > 0)
        rep["quantity"] = np.where(ok, rep.quantity ** (1 - w) * rep.quantity_ms1 ** w, np.nan)
    print(f"arm {arm}", flush=True)
    runs = sorted(rep.filename.unique())
    rep["species"] = rep.proteins.map(species)
    parts = []
    for stem in runs:
        r = rts(qdir, stem, rep[rep.filename == stem])
        r["filename"] = stem
        parts.append(r)
    e = rep.merge(pd.concat(parts, ignore_index=True), on=["filename", "peptide", "charge"], how="left")
    print(f"rows with an apex RT: {e.p2_rtstar.notna().sum()} of {len(e)}", flush=True)
    w = e.pivot_table(index=["peptide", "charge"], columns="filename", values="quantity", aggfunc="first").reindex(columns=runs)
    full = w[(w > 0).all(axis=1)].dropna()
    if full.empty:
        raise SystemExit(f"arm {arm}: no precursor quantified in all {len(runs)} runs; nothing to calibrate")
    dev = np.log2(full)
    dev = dev.sub(dev.mean(axis=1), axis=0)
    prt = e.pivot_table(index=["peptide", "charge"], columns="filename", values="p2_rtstar", aggfunc="first").reindex(columns=runs)
    med_rt = prt.median(axis=1)
    e["prec_rt"] = e.set_index(["peptide", "charge"]).index.map(med_rt)
    own_rt = prt.reindex(dev.index)
    keep = [c for c in rep.columns if c != "species"]
    half = np.array([zlib.crc32(f"{p}/{z}".encode()) & 1 for p, z in dev.index])
    print(f"precursors in every run: {len(dev)}", flush=True)

    def write(name, curves, by_own):
        logf = np.empty(len(e))
        for r in runs:
            sel = (e.filename == r).values
            x = (e.p2_rtstar if by_own else e.prec_rt).values[sel]
            x = np.where(np.isnan(x), np.nanmedian(x), x)
            logf[sel] = apply(curves[r], x)
        e["quantity_normalized"] = e.quantity / 2 ** logf
        n, med, by, cv = quick(e, "quantity_normalized", runs)
        print(f"{name:8s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  "
              f"E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f}", flush=True)
        pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{name}.dia_quant.parquet"))

    for b in (1, 12):
        mrt = med_rt.reindex(dev.index).values
        write(f"med{b}", {r: curve(mrt, dev[r].values, b) for r in runs}, False)
        write(f"own{b}", {r: curve(own_rt[r].values, dev[r].values, b) for r in runs}, True)
    def cv_curves(mask):
        """Curves over the precursors in `mask`, bins chosen by two-fold cross-validation."""
        rt_m = own_rt[mask]
        dv = dev[mask]
        hf = half[mask.values if hasattr(mask, "values") else mask]
        min_half = min(int(((hf == h) & rt_m[r].notna().values).sum()) for h in (0, 1) for r in runs)
        scores = {}
        for b in bin_candidates(min_half):
            s = []
            for h in (0, 1):
                fit, test = hf == h, hf != h
                for r in runs:
                    c = curve(rt_m[r].values[fit], dv[r].values[fit], b)
                    s.append(np.abs(dv[r].values[test] - apply(c, rt_m[r].values[test])))
            scores[b] = float(np.median(np.concatenate(s)))
        best = min(scores, key=lambda b: (scores[b], b))
        print("cv scores: " + "  ".join(f"{b}:{v:.5f}" for b, v in scores.items()) + f"  -> {best} bins", flush=True)
        return {r: curve(rt_m[r].values, dv[r].values, best) for r in runs}, best

    first, first_bins = cv_curves(np.ones(len(dev), bool))
    write("cv", first, True)
    resid = pd.DataFrame({r: dev[r].values - apply(first[r], np.where(own_rt[r].isna(), np.nanmedian(own_rt[r]), own_rt[r].values)) for r in runs}, index=dev.index)
    var = resid.var(axis=1).values
    for q in (0.5, 0.25):
        mask = var <= np.quantile(var, q)
        print(f"stable{q}: {int(mask.sum())} precursors with cross-run variance <= its {q} quantile", flush=True)
        write(f"stable{q}", cv_curves(mask)[0], True)
    mrt = own_rt.mean(axis=1).values
    order = np.argsort(mrt, kind="stable")
    mask = np.zeros(len(dev), bool)
    for s in np.array_split(order, first_bins):
        mask[s[var[s] <= np.median(var[s])]] = True
    print(f"strat: {int(mask.sum())} precursors, stable half within each of {first_bins} RT strata", flush=True)
    write("strat", cv_curves(mask)[0], True)


if __name__ == "__main__":
    main()
