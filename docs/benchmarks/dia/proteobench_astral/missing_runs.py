"""missing_runs.py <quant_dir> <dia_quant.parquet> <diann report.parquet> <out_dir>: why andes misses
runs of the precursors it reports, and what their quantities would do.

A missing run is a run where finalize did not report a precursor it reports elsewhere. Its
candidate is the run's pass-2 target row of the precursor (own before transferred) with a quantity
window, quantified as finalize would (quant_lab.py base: the precursor's ion choice and mixture
scales from its reported rows). Each candidate carries:
  q        its precursor-level q in the run's Percolator results (the class-wise reported q
           decides reporting; this one shows how near the cut it is)
  inside   whether its quantity window holds the precursor's expected apex from its reported runs
           (fill_rt.py)
  diann    whether DIA-NN 2.5.0 reports the precursor in that run (run Q.Value <= 0.01; key
           stripped sequence, oxidations, charge as error_budget.py). A diagnostic label only.
The profile compares candidates DIA-NN reports with those it does not.

Arms (rows added to finalize's table, normalisation factors of base):
  base      reported rows only (checked against quantity_frag)
  oracle    every candidate DIA-NN reports
  oracle_in oracle, window holding the expected apex
  fillrt    every candidate whose window holds the expected apex (label-free)
  fill4     fillrt for precursors reported in a majority of the study's runs (label-free; it adds
            no precursor to the scored set, so its .all table is what a user would get)
  q05, q10  every candidate with q <= 0.05 / 0.10 (label-free; a relaxed cut for precursors
            the study already reports)
Each arm is written twice: <arm>.dia_quant.parquet over the precursors base scores (>= 3 runs,
both conditions; a fixed set, so the score compares the same precursors) and
<arm>.all.dia_quant.parquet over every precursor. rt_norm.py applies finalize's normalisation to either.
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
from error_budget import key_of_andes  # noqa: E402
from fill_rt import drift  # noqa: E402

COLS = ["peptide", "charge", "decoy", "xfer", "spec_id", "quant_ion_area", "quant_rt_lo", "quant_rt_hi", "p2_rtstar"]
RUN_Q = 0.01


def diann_set(path):
    d = pq.read_table(path, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                     "Precursor.Charge"]).to_pandas()
    d = d[d["Q.Value"] <= RUN_Q]
    key = (d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/"
           + d["Precursor.Charge"].astype(str))
    return set(zip(d.Run.astype(str), key))


def percolator_q(fin_dir, base, stem):
    p = pd.read_csv(os.path.join(fin_dir, f"{base}.{stem}.percolator.target.psms.txt"), sep="\t",
                    usecols=["PSMId", "q-value", "peptide"])
    p = p.rename(columns={"PSMId": "spec_id", "q-value": "q"}).drop_duplicates(["spec_id", "peptide"])
    p["spec_id"] = p.spec_id.astype(str)
    return p


def describe(c, label):
    n = len(c)
    if n == 0:
        print(f"  {label}: none", flush=True)
        return
    qq = c.q.dropna()
    print(f"  {label}: n {n}, with a quantity {int(np.isfinite(c.v).sum())}, window holds the expected apex "
          f"{c.inside.mean():.3f}, transferred {c.xfer_i.mean():.3f}, Percolator q known {len(qq)}: "
          f"<= 0.02 {(qq <= 0.02).mean():.3f}, <= 0.05 {(qq <= 0.05).mean():.3f}, <= 0.10 {(qq <= 0.10).mean():.3f}, "
          f"median {qq.median():.3f}; level against the reported runs (log2) median {np.nanmedian(c.level):.2f}",
          flush=True)


def main():
    qdir, src, dn_path, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    fin_dir = os.path.dirname(os.path.abspath(src))
    base_name = os.path.basename(src).replace(".dia_quant.parquet", "")
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    per_run = {stem: ql.load(qdir, stem, rep[rep.filename == stem]) for stem in runs}
    plan = ql.plans(per_run, runs)
    dn = diann_set(dn_path)
    keys = rep.drop_duplicates(["peptide", "charge"])[["peptide", "charge"]].copy()
    keys["key"] = key_of_andes(keys)
    key_of = dict(zip(zip(keys.peptide, keys.charge), keys.key))

    base_vals = []
    for stem in runs:
        m = per_run[stem]
        for (p, z), a in zip(zip(m.peptide, m.charge), m.quant_ion_area):
            base_vals.append((stem, p, z, ql.base_quantity(plan[(p, z)], a) if (p, z) in plan and len(a) else np.nan))
    b = pd.DataFrame(base_vals, columns=["filename", "peptide", "charge", "q"])
    level_ref = np.log2(b[b.q > 0].groupby(["peptide", "charge"]).q.median())

    tabs, rt = {}, []
    for stem in runs:
        names = pq.read_schema(ia.pass2_path(qdir, stem)).names
        t = pq.read_table(ia.pass2_path(qdir, stem), columns=[c for c in COLS if c in names]).to_pandas()
        t = t[~t.decoy]
        t["xfer_i"] = (t.xfer > 0.5).astype(int) if "xfer" in t else 0
        t = t.sort_values(["peptide", "charge", "xfer_i"]).drop_duplicates(["peptide", "charge"])
        t["spec_id"] = t.spec_id.astype(str)
        t = t.merge(percolator_q(fin_dir, base_name, stem), on=["spec_id", "peptide"], how="left")
        tabs[stem] = t
        m = per_run[stem][["peptide", "charge", "xfer_i"]].merge(
            t[["peptide", "charge", "xfer_i", "p2_rtstar"]], on=["peptide", "charge", "xfer_i"], how="left")
        m["filename"] = stem
        rt.append(m)
    rt = pd.concat(rt, ignore_index=True)
    rt = rt[np.isfinite(rt.p2_rtstar)]
    rt["dev"] = rt.p2_rtstar - rt.groupby(["peptide", "charge"]).p2_rtstar.transform("median")
    curves = {s: drift(g.p2_rtstar.to_numpy(), g.dev.to_numpy()) for s, g in rt.groupby("filename")}
    rt["aligned"] = np.nan
    for s, g in rt.groupby("filename"):
        rt.loc[g.index, "aligned"] = g.p2_rtstar - np.interp(g.p2_rtstar, *curves[s])
    centre = rt.groupby(["peptide", "charge"]).aligned.median()
    reported = {s: set(zip(per_run[s].peptide, per_run[s].charge)) for s in runs}

    cand, no_row = [], {True: 0, False: 0}
    for stem in runs:
        t = tabs[stem]
        rows = dict(zip(zip(t.peptide, t.charge), zip(t.xfer_i, t.quant_ion_area, t.quant_rt_lo, t.quant_rt_hi, t.q)))
        for pz in plan:
            if pz in reported[stem]:
                continue
            in_dn = (stem, key_of.get(pz, "")) in dn
            r = rows.get(pz)
            if r is None or r[1] is None or len(r[1]) == 0 or not np.isfinite(r[2]):
                no_row[in_dn] += 1
                continue
            x, a, lo, hi, q = r
            v = ql.base_quantity(plan[pz], a)
            c = centre.get(pz, np.nan)
            exp = c + np.interp(c, *curves[stem]) if np.isfinite(c) else np.nan
            lvl = np.log2(v) - level_ref.get(pz, np.nan) if v > 0 else np.nan
            cand.append((stem, pz[0], pz[1], int(x), v, bool(lo <= exp <= hi), q, in_dn, lvl))
    c = pd.DataFrame(cand, columns=["filename", "peptide", "charge", "xfer_i", "v", "inside", "q", "diann", "level"])
    print(f"missing runs of reported precursors: DIA-NN reports {int(c.diann.sum()) + no_row[True]} "
          f"(no andes candidate {no_row[True]}), not {int((~c.diann).sum()) + no_row[False]} "
          f"(no andes candidate {no_row[False]})", flush=True)
    describe(c[c.diann], "DIA-NN reports")
    describe(c[~c.diann], "DIA-NN does not")
    for s in runs:
        cs = c[c.filename == s]
        print(f"  {s}: candidates {len(cs)}, DIA-NN reports {int(cs.diann.sum())}", flush=True)

    meta = rep.drop_duplicates(["peptide", "charge"]).set_index(["peptide", "charge"])
    keep = list(rep.columns)
    rep["species"] = rep.proteins.map(ia.species)
    e0 = rep.drop(columns=["quantity", "quantity_normalized"]).merge(b, on=["filename", "peptide", "charge"], how="left")
    e0["quantity"] = e0.q.where(e0.q > 0)
    e0 = e0.drop(columns=["q"])
    rel = (e0.quantity / e0.quantity_frag - 1).abs()
    print(f"base reproduces quantity_frag: {int((rel < 1e-4).sum())} of {int(rel.notna().sum())}", flush=True)
    f0 = ia.factors(e0, "quantity", runs)
    e0["quantity_normalized"] = e0.quantity / e0.filename.map(f0)
    w0 = e0.pivot_table(index=["peptide", "charge"], columns="filename", values="quantity_normalized", aggfunc="first")
    w0 = w0.reindex(columns=runs)
    in_a = (w0[[r for r in runs if "_A_" in r]] > 0).any(axis=1)
    in_b = (w0[[r for r in runs if "_B_" in r]] > 0).any(axis=1)
    base_set = set(w0[((w0 > 0).sum(axis=1) >= 3) & in_a & in_b].index)
    n_rep = (w0 > 0).sum(axis=1).to_dict()
    MAJORITY = len(runs) // 2 + 1
    ok = c[np.isfinite(c.v) & (c.v > 0)]
    arms = (("base", None), ("oracle", ok[ok.diann]), ("oracle_in", ok[ok.diann & ok.inside]),
            ("fillrt", ok[ok.inside]), ("fill4", ok[ok.inside & [n_rep.get(k, 0) >= MAJORITY for k in zip(ok.peptide, ok.charge)]]),
            ("q05", ok[ok.q <= 0.05]), ("q10", ok[ok.q <= 0.10]))
    for arm, sel in arms:
        e = e0
        if sel is not None:
            add = sel.copy().reset_index(drop=True)
            mm = meta.loc[list(zip(add.peptide, add.charge))][["proteins"]].reset_index(drop=True)
            add = pd.concat([add, mm], axis=1)
            add["quantity"] = add.v
            add["quantity_frag"] = add.v
            add["quantity_ms1"] = np.nan
            add["q_value"] = add.q
            add["evidence_type"] = np.where(add.xfer_i > 0, "transfer", "identified")
            add["species"] = add.proteins.map(ia.species)
            cols = [k for k in e0.columns if k in add.columns and k != "quantity_normalized"]
            e = pd.concat([e0.drop(columns=["quantity_normalized"]), add[cols]], ignore_index=True)
            e["quantity_normalized"] = e.quantity / e.filename.map(f0)
        fixed = e[[k in base_set for k in zip(e.peptide, e.charge)]]
        n, med, by, cv = ia.quick(fixed, "quantity_normalized", runs)
        n2, med2, by2, cv2 = ia.quick(e, "quantity_normalized", runs)
        added = 0 if sel is None else len(sel)
        print(f"{arm:9s} added {added:6d} | fixed set n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  "
              f"Y {by['YEAST']:.4f}  E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 Y/E {by['lY']:.3f}/{by['lE']:.3f} | all n {n2:6d}  "
              f"median|eps| {med2:.4f}  E {by2['ECOLI']:.4f}", flush=True)
        pq.write_table(pa.Table.from_pandas(fixed[keep], preserve_index=False), os.path.join(out, f"{arm}.dia_quant.parquet"))
        pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{arm}.all.dia_quant.parquet"))


if __name__ == "__main__":
    main()
