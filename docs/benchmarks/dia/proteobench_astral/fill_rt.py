"""fill_rt.py <quant_dir> <dia_quant.parquet> <out_dir>: fill.py with an RT check. Quantities of a
reported precursor in the runs where finalize did not report it (its row there is above the q-value
cut), only where the run's quantity window sits where the reported runs put the precursor.

A missing run's candidate is the run's pass-2 target row of the precursor (the run's own row before
a transferred one) with a quantity window. Its quantity is finalize's (quant_lab.py base: the
precursor's ion choice and mixture scales from its reported rows), so a filled run sums the same
ions as the reported ones. The precursor's expected apex in a run is the median over its reported
runs of their apex RT (p2_rtstar) less each run's RT drift, plus the run's drift there; the drift
of a run is the median deviation from the precursor medians in 20 equal-count bins of the
reported rows' RT, linearly interpolated (as outlier_runs.py).

  base     reported rows only (checked against quantity_frag)
  fillall  every missing run with a candidate quantity
  fillrt   a missing run whose candidate's quantity window holds the expected apex

The quick score of ion_arms.py is printed on all precursors and on base's precursors (same set);
rt_norm.py applies finalize's normalisation to an arm's table.
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_arms as ia  # noqa: E402
import quant_lab as ql  # noqa: E402

DRIFT_BINS = 20
COLS = ["peptide", "charge", "decoy", "xfer", "spec_id", "quant_ion_area", "quant_rt_lo", "quant_rt_hi", "p2_rtstar"]


def drift(rt, dev):
    o = np.argsort(rt, kind="stable")
    parts = [p for p in np.array_split(o, DRIFT_BINS) if len(p)]
    return np.array([rt[p].mean() for p in parts]), np.array([np.median(dev[p]) for p in parts])


def main():
    qdir, src, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    per_run = {stem: ql.load(qdir, stem, rep[rep.filename == stem]) for stem in runs}
    plan = ql.plans(per_run, runs)
    tabs = {}
    for stem in runs:
        names = pq.read_schema(ia.pass2_path(qdir, stem)).names
        t = pq.read_table(ia.pass2_path(qdir, stem), columns=[c for c in COLS if c in names]).to_pandas()
        t = t[~t.decoy]
        t["xfer_i"] = (t.xfer > 0.5).astype(int) if "xfer" in t else 0
        tabs[stem] = t.sort_values(["peptide", "charge", "xfer_i"]).drop_duplicates(["peptide", "charge"])
    rt = []
    for stem in runs:
        m = per_run[stem]
        t = tabs[stem][["peptide", "charge", "xfer_i", "p2_rtstar"]]
        r = m[["peptide", "charge", "xfer_i"]].merge(t, on=["peptide", "charge", "xfer_i"], how="left")
        r["filename"] = stem
        rt.append(r)
    rt = pd.concat(rt, ignore_index=True)
    rt = rt[np.isfinite(rt.p2_rtstar)]
    rt["dev"] = rt.p2_rtstar - rt.groupby(["peptide", "charge"]).p2_rtstar.transform("median")
    curves = {s: drift(g.p2_rtstar.to_numpy(), g.dev.to_numpy()) for s, g in rt.groupby("filename")}
    rt["aligned"] = np.nan
    for s, g in rt.groupby("filename"):
        rt.loc[g.index, "aligned"] = g.p2_rtstar - np.interp(g.p2_rtstar, *curves[s])
    centre = rt.groupby(["peptide", "charge"]).aligned.median()
    reported = {s: set(zip(per_run[s].peptide, per_run[s].charge)) for s in runs}
    fills = []
    n_cand = n_q = n_rt = 0
    for stem in runs:
        t = tabs[stem]
        t = t[[(p, z) in plan and (p, z) not in reported[stem] for p, z in zip(t.peptide, t.charge)]]
        for p, z, x, a, lo, hi in zip(t.peptide, t.charge, t.xfer_i, t.quant_ion_area, t.quant_rt_lo, t.quant_rt_hi):
            if a is None or len(a) == 0 or not np.isfinite(lo):
                continue
            n_cand += 1
            v = ql.base_quantity(plan[(p, z)], a)
            if not np.isfinite(v):
                continue
            n_q += 1
            c = centre.get((p, z), np.nan)
            exp = c + np.interp(c, *curves[stem]) if np.isfinite(c) else np.nan
            inside = bool(lo <= exp <= hi)
            n_rt += inside
            fills.append((stem, p, z, x, v, inside))
    print(f"missing runs with a candidate window {n_cand}, with a quantity {n_q}, window holds the expected apex {n_rt}",
          flush=True)
    f = pd.DataFrame(fills, columns=["filename", "peptide", "charge", "xfer_i", "q", "inside"])
    meta = rep.drop_duplicates(["peptide", "charge"]).set_index(["peptide", "charge"])
    base_vals = []
    for stem in runs:
        m = per_run[stem]
        for (p, z), a in zip(zip(m.peptide, m.charge), m.quant_ion_area):
            base_vals.append((stem, p, z, ql.base_quantity(plan[(p, z)], a) if (p, z) in plan and len(a) else np.nan))
    b = pd.DataFrame(base_vals, columns=["filename", "peptide", "charge", "q"])
    keep = [c for c in rep.columns if c != "species"]
    rep["species"] = rep.proteins.map(ia.species)
    e0 = rep.drop(columns=["quantity", "quantity_normalized"]).merge(b, on=["filename", "peptide", "charge"], how="left")
    e0["quantity"] = e0.q.where(e0.q > 0)
    e0 = e0.drop(columns=["q"])
    rel = (e0.quantity / e0.quantity_frag - 1).abs()
    print(f"base reproduces quantity_frag: {int((rel < 1e-4).sum())} of {int(rel.notna().sum())}", flush=True)
    f0 = ia.factors(e0, "quantity", runs)
    e0["quantity_normalized"] = e0.quantity / e0.filename.map(f0)
    w0 = e0.pivot_table(index=["peptide", "charge"], columns="filename", values="quantity_normalized", aggfunc="first")
    base_set = set(w0[(w0 > 0).sum(axis=1) >= 3].index)
    for arm, sel in (("base", None), ("fillall", f), ("fillrt", f[f.inside])):
        e = e0
        if sel is not None:
            add = sel.copy()
            mm = meta.loc[list(zip(add.peptide, add.charge))][["proteins"]].reset_index(drop=True)
            add = pd.concat([add.reset_index(drop=True), mm], axis=1)
            add["quantity"] = add.q
            add["quantity_frag"] = add.q
            add["quantity_ms1"] = np.nan
            add["q_value"] = np.nan
            add["evidence_type"] = np.where(add.xfer_i > 0, "transfer", "direct")
            add["species"] = add.proteins.map(ia.species)
            e = pd.concat([e0.drop(columns=["quantity_normalized"]), add[[c for c in e0.columns if c in add.columns
                                                                         and c != "quantity_normalized"]]],
                          ignore_index=True)
            e["quantity_normalized"] = e.quantity / e.filename.map(f0)
        n, med, by, cv = ia.quick(e, "quantity_normalized", runs)
        same = e[[k in base_set for k in zip(e.peptide, e.charge)]]
        n2, med2, by2, cv2 = ia.quick(same, "quantity_normalized", runs)
        print(f"{arm:8s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  E {by['ECOLI']:.4f}  "
              f"CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f} | same set n {n2:6d}  "
              f"median|eps| {med2:.4f}  H {by2['HUMAN']:.4f}  Y {by2['YEAST']:.4f}  E {by2['ECOLI']:.4f}  CV {cv2:.4f}",
              flush=True)
        pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{arm}.dia_quant.parquet"))


if __name__ == "__main__":
    main()
