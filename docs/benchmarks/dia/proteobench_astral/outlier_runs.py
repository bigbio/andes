"""outlier_runs.py <quant_dir> <dia_quant.parquet>: what sets a wild run apart from its replicates.

A wild run (as in error_budget.py): in a condition with 3 quantified runs, a run more than 1 log2
from the mean of the other two while those two agree within 0.5 (quantity_normalized). For each
wild run and its two condition mates, from the pass-2 rows finalize reported:
  direction   wild run above or below its mates
  rt_dev      the quantity-window centre's distance from the precursor's median centre over its
              runs, after removing each run's RT drift (median deviation in 20 RT bins), in units
              of the row's half window: above 1 the run integrated a different peak
  transfer    the row is a transferred row (evidence_type)
  corr        median co-elution correlation of the row's ions
  own         median mixture own share of the row's ions
  ms1         the MS1 quantity agrees with the move: the run's log2 MS1 quantity minus its mates'
              mean, against the same for the fragment quantity (sign agreement)"""
import os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import EXPECTED, species, pass2_path, match_rows

COLS = ["peptide", "charge", "decoy", "quant_frag", "xfer", "quant_rt_lo", "quant_rt_hi", "quant_ion_corr",
        "quant_ion_own", "p2_cor", "p2_ms1_corr"]


def load(qdir, stem, rows):
    t = pq.read_table(pass2_path(qdir, stem), columns=COLS).to_pandas()
    t = t[~t.decoy]
    m = match_rows(t, rows)
    m = m.merge(rows[["peptide", "charge", "quantity_normalized", "quantity_ms1"]], on=["peptide", "charge"])
    m["filename"] = stem
    return m


def main():
    qdir, src = sys.argv[1:3]
    rep = pq.read_table(src).to_pandas()
    rep = rep[rep.proteins.map(species).isin(EXPECTED.keys())]
    runs = sorted(rep.filename.unique())
    d = pd.concat([load(qdir, r, rep[rep.filename == r]) for r in runs], ignore_index=True)
    d["centre"] = (d.quant_rt_lo + d.quant_rt_hi) / 2
    d["half"] = (d.quant_rt_hi - d.quant_rt_lo) / 2
    d["lq"] = np.log2(d.quantity_normalized.where(d.quantity_normalized > 0))
    d["lm"] = np.log2(d.quantity_ms1.where(d.quantity_ms1 > 0))
    d["corr"] = d.quant_ion_corr.map(lambda v: np.nanmedian(v) if v is not None and len(v) else np.nan)
    d["own"] = d.quant_ion_own.map(lambda v: np.nanmedian(v) if v is not None and len(v) else np.nan)
    d["pc"] = d.peptide + "/" + d.charge.astype(str)
    d["dev"] = d.centre - d.groupby("pc").centre.transform("median")
    d["bin"] = d.groupby("filename").centre.transform(lambda x: pd.qcut(x, 20, labels=False, duplicates="drop"))
    d["dev"] -= d.groupby(["filename", "bin"]).dev.transform("median")
    d["rt_dev"] = (d.dev.abs() / d.half).where(d.half > 0)
    d["cond"] = np.where(d.filename.str.contains("_A_"), "A", "B")
    print(f"rows {len(d)}, runs {len(runs)}; rt_dev > 1 in {(d.rt_dev > 1).mean():.1%} of rows")
    wild, mates = [], []
    for (pc, c), g in d.groupby(["pc", "cond"]):
        if len(g) != 3 or g.lq.isna().any():
            continue
        x = g.lq.to_numpy()
        for k in range(3):
            o = [j for j in range(3) if j != k]
            if abs(x[o[0]] - x[o[1]]) <= 0.5 and abs(x[k] - x[o].mean()) > 1.0:
                w = g.iloc[k].copy()
                w["up"] = x[k] > x[o].mean()
                w["d_frag"] = x[k] - x[o].mean()
                w["d_ms1"] = g.lm.iloc[k] - g.lm.iloc[o].mean()
                wild.append(w)
                mates.append(g.iloc[o])
    w = pd.DataFrame(wild)
    m = pd.concat(mates)
    n3 = sum(1 for _, g in d.groupby(["pc", "cond"]) if len(g) == 3)
    print(f"conditions with 3 runs: {n3}; wild runs {len(w)} ({len(w) / max(n3, 1):.1%}); above mates {w.up.mean():.1%}")
    for lab, t in (("wild", w), ("mates", m), ("all rows", d)):
        print(f"  {lab:8s} n {len(t):7d}: rt_dev > 1 {(t.rt_dev > 1).mean():.1%}, rt_dev median {t.rt_dev.median():.2f}, "
              f"transfer {(t.xfer > 0.5).mean():.1%}, ion corr {t['corr'].median():.3f}, own {t.own.median():.3f}, "
              f"p2_cor {t.p2_cor.median():.3f}, ms1 corr {t.p2_ms1_corr.median():.3f}")
    for up in (True, False):
        t = w[w.up == up]
        ok = t.d_ms1.notna()
        agree = (np.sign(t.d_ms1[ok]) == np.sign(t.d_frag[ok])).mean()
        print(f"  wild {'above' if up else 'below'} mates n {len(t)}: rt_dev > 1 {(t.rt_dev > 1).mean():.1%}, "
              f"transfer {(t.xfer > 0.5).mean():.1%}, MS1 moves the same way {agree:.1%}, "
              f"median MS1 move {t.d_ms1.median():+.2f} vs fragment {t.d_frag.median():+.2f}")


if __name__ == "__main__":
    main()
