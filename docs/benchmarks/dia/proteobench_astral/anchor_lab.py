"""anchor_lab.py <quant_dir> <dia_quant.parquet> <anchored_dir> <out_dir>: quantity arms that move a
reported row's window to its anchor, the precursor's expected retention time in the run from its
other runs (anchors.py), when the row's own window does not hold it.

<anchored_dir> holds the experimental `<stem>.anchor.tsv` of `andes quant extract` (branch
exp/anchor-quant): per target row with an anchor, the quantity window reached from the anchor's
cycle and its per-ion areas, backgrounds and correlations. A row is off its anchor when its own
quantity window does not hold the anchor. Every quantity is finalize's (quant_lab.py base: the
precursor's ion choice and mixture scales from its reported rows) over the window used.

  base       the own window (checked against quantity_frag)
  off        an off row takes the anchored window
  offcorr    an off row takes the anchored window when its chosen ions' median co-elution
             correlation there is higher than in the own window
  offdisj    offcorr, for an off row whose anchored window does not overlap its own
  offc8      offcorr with the row's own ion ranking: the mean correlation of its 8 best
             co-eluting ions in each window (no study ion choice; what extract can see)
  offcmed    offcorr with the median correlation of all the row's ions in each window

Normalisation and the quick score are those of ion_arms.py; rt_norm.py applies finalize's
normalisation to an arm's table.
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

ARMS = ["base", "off", "offcorr", "offdisj", "offc8", "offcmed"]
CO_ELUTING_IONS = 8


def top_corr(c):
    """Mean of the CO_ELUTING_IONS highest correlations of a row's ions in a window."""
    c = np.sort(np.asarray(c, float)[np.isfinite(c)])[::-1][:CO_ELUTING_IONS]
    return float(c.mean()) if len(c) else np.nan


def floats(s):
    return np.array(s.split(","), float) if isinstance(s, str) and s else np.zeros(0)


def sel_corr(p, c):
    c = np.asarray(c, float)
    s = p["sel"][p["sel"] < len(c)]
    return float(np.nanmedian(c[s])) if len(s) else np.nan


def main():
    qdir, src, adir, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    per_run = {stem: ql.load(qdir, stem, rep[rep.filename == stem]) for stem in runs}
    plan = ql.plans(per_run, runs)
    vals = {a: [] for a in ARMS}
    for stem in runs:
        m = per_run[stem]
        sc = pd.read_csv(os.path.join(adir, stem + ".anchor.tsv"), sep="\t")
        sc = sc.drop_duplicates(["peptide", "charge", "xfer"]).set_index(["peptide", "charge", "xfer"])
        n_off = n_anchor = n_same = n_same_ok = n_corr = n_disj = 0
        for i, (p, z, x) in enumerate(zip(m.peptide, m.charge, m.xfer_i)):
            a = np.asarray(m.quant_ion_area[i], float)
            row = (stem, p, z)
            key = (p, z)
            if key not in plan or len(a) == 0:
                for arm in ARMS:
                    vals[arm].append(row + (np.nan,))
                continue
            pl = plan[key]
            qb = ql.base_quantity(pl, a)
            choice = dict.fromkeys(ARMS, qb)
            if (p, z, x) in sc.index:
                s = sc.loc[(p, z, x)]
                n_anchor += 1
                aa = floats(s["area"])
                qa = ql.base_quantity(pl, aa) if len(aa) == len(a) else np.nan
                lo, hi = m.rt_lo[i], m.rt_hi[i]
                off = not (lo - 1e-6 <= s["anchor_rt"] <= hi + 1e-6)
                if not off:
                    n_same += 1
                    n_same_ok += bool(np.isfinite(qa) and np.isfinite(qb) and abs(qa / qb - 1) < 1e-4)
                else:
                    n_off += 1
                    better = sel_corr(pl, floats(s["corr"])) > sel_corr(pl, m.quant_ion_corr[i])
                    disj = s["rt_lo"] > hi or s["rt_hi"] < lo
                    n_corr += better
                    n_disj += better and disj
                    choice["off"] = qa
                    ca, co = floats(s["corr"]), np.asarray(m.quant_ion_corr[i], float)
                    if top_corr(ca) > top_corr(co):
                        choice["offc8"] = qa
                    if np.nanmedian(ca) > np.nanmedian(co) if len(ca) and len(co) else False:
                        choice["offcmed"] = qa
                    if better:
                        choice["offcorr"] = qa
                        if disj:
                            choice["offdisj"] = qa
            for arm in ARMS:
                vals[arm].append(row + (choice[arm],))
        print(f"{stem}: {len(m)} rows, {n_anchor} anchored, {n_same} hold the anchor ({n_same_ok} same quantity), "
              f"{n_off} off, {n_corr} of them co-elute better at the anchor, {n_disj} of those disjoint", flush=True)
    keep = [c for c in rep.columns if c != "species"]
    rep["species"] = rep.proteins.map(ia.species)
    for arm, v in vals.items():
        q = pd.DataFrame(v, columns=["filename", "peptide", "charge", "q"])
        e = rep.drop(columns=["quantity", "quantity_normalized"]).merge(q, on=["filename", "peptide", "charge"], how="left")
        e["quantity"] = e.q.where(e.q > 0)
        e = e.drop(columns=["q"])
        rel = (e.quantity / e.quantity_frag - 1).abs()
        print(f"{arm} reproduces quantity_frag: {int((rel < 1e-4).sum())} of {int(rel.notna().sum())}", flush=True)
        f = ia.factors(e, "quantity", runs)
        e["quantity_normalized"] = e.quantity / e.filename.map(f)
        n, med, by, cv = ia.quick(e, "quantity_normalized", runs)
        print(f"{arm:8s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  "
              f"E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f}", flush=True)
        pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{arm}.dia_quant.parquet"))


if __name__ == "__main__":
    main()
