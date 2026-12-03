"""anchors.py <quant_dir> <dia_quant.parquet> <out_quant_dir>: each reported precursor's expected
retention time in every run from its other runs, for the experimental anchored quantities of
`andes quant extract` (`<out_quant_dir>/dia_pass2/anchors/<stem>.tsv`).

A reported row's place is its quantity-window centre. A run's RT drift is the median deviation of
its rows' centres from their precursors' medians in 20 equal-count bins of the centre, linearly
interpolated. The anchor of a precursor in run r is the median over its reported runs other than r
of their drift-corrected centres, plus r's drift there; a precursor reported only in r has none.

With a 4th argument `nominees`, a run's places are instead the nominating scan RTs (apex_rt) of
all its own target nominees (dia_pass2/nominees), and the drift is fitted on the confident ones
(pool dia_llr above 15, pass 2's confident level): what `andes quant extract` can see before
any identification.

With `pass2`, they are the pass-2 best-cycle RTs (p2_rtstar) of every own target row of the run's
search (dia_pass2/<stem>.parquet, before transfer), the drift fitted on the confident ones.
With `pass2q`, only the target rows within 1 % target-decoy FDR of the run's own p2_dia_llr
ranking, all used for the drift.
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_arms as ia  # noqa: E402

DRIFT_BINS = 20
CONFIDENT_LLR = 15.0
RUN_FDR = 0.01


def drift(rt, dev):
    o = np.argsort(rt, kind="stable")
    parts = [p for p in np.array_split(o, DRIFT_BINS) if len(p)]
    return np.array([rt[p].mean() for p in parts]), np.array([np.median(dev[p]) for p in parts])


def main():
    qdir, src, out = sys.argv[1:4]
    source = sys.argv[4] if len(sys.argv) > 4 else "reported"
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    parts = []
    for stem in runs:
        if source == "nominees":
            t = pq.read_table(os.path.join(qdir, "dia_pass2", "nominees", stem + ".parquet"),
                              columns=["peptide", "charge", "decoy", "dia_llr", "apex_rt"]).to_pandas()
            t = t[~t.decoy].drop_duplicates(["peptide", "charge"])
            parts.append(pd.DataFrame({"filename": stem, "peptide": t.peptide, "charge": t.charge, "c": t.apex_rt,
                                       "conf": t.dia_llr > CONFIDENT_LLR}))
            continue
        if source in ("pass2", "pass2q"):
            t = pq.read_table(os.path.join(qdir, "dia_pass2", stem + ".parquet"),
                              columns=["peptide", "charge", "decoy", "p2_dia_llr", "p2_rtstar"]).to_pandas()
            if source == "pass2q":
                t = t.sort_values("p2_dia_llr", ascending=False, kind="stable")
                fdr = t.decoy.cumsum() / (~t.decoy).cumsum().clip(lower=1)
                t = t[(fdr[::-1].cummin()[::-1] <= RUN_FDR).to_numpy()]
            t = t[~t.decoy].drop_duplicates(["peptide", "charge"])
            conf = t.p2_dia_llr > CONFIDENT_LLR if source == "pass2" else True
            parts.append(pd.DataFrame({"filename": stem, "peptide": t.peptide, "charge": t.charge,
                                       "c": t.p2_rtstar.astype(float), "conf": conf}))
            continue
        path = ia.pass2_path(qdir, stem)
        cols = ["peptide", "charge", "decoy", "quant_frag", "quant_rt_lo", "quant_rt_hi"]
        cols += ["xfer"] if "xfer" in pq.read_schema(path).names else []
        t = pq.read_table(path, columns=cols).to_pandas()
        m = ia.match_rows(t[~t.decoy], rep[rep.filename == stem])
        m = m.assign(filename=stem, c=(m.quant_rt_lo + m.quant_rt_hi) / 2, conf=True)
        parts.append(m[["filename", "peptide", "charge", "c", "conf"]])
    d = pd.concat(parts, ignore_index=True)
    d = d[np.isfinite(d.c)]
    d["dev"] = d.c - d[d.conf].groupby(["peptide", "charge"]).c.transform("median").reindex(d.index)
    fit = d[d.conf & np.isfinite(d.dev)]
    curves = {s: drift(g.c.to_numpy(), g.dev.to_numpy()) for s, g in fit.groupby("filename")}
    d["al"] = np.nan
    for s, g in d.groupby("filename"):
        d.loc[g.index, "al"] = g.c - np.interp(g.c, *curves[s])
    wide = d.pivot_table(index=["peptide", "charge"], columns="filename", values="al", aggfunc="first").reindex(columns=runs)
    os.makedirs(os.path.join(out, "dia_pass2", "anchors"), exist_ok=True)
    x = wide.to_numpy()
    for j, stem in enumerate(runs):
        others = np.delete(x, j, axis=1)
        with np.errstate(all="ignore"):
            c = np.nanmedian(others, axis=1)
        ok = np.isfinite(c)
        a = c[ok] + np.interp(c[ok], *curves[stem])
        idx = wide.index[ok]
        f = pd.DataFrame({"peptide": idx.get_level_values(0), "charge": idx.get_level_values(1), "rt": a})
        f.to_csv(os.path.join(out, "dia_pass2", "anchors", stem + ".tsv"), sep="\t", index=False)
        own = np.isfinite(x[ok, j])
        print(f"{stem}: {ok.sum()} anchors; reported here {own.sum()}, |own - anchor| median "
              f"{np.nanmedian(np.abs(x[ok, j][own] + np.interp(x[ok, j][own], *curves[stem]) - a[own])):.3f} min",
              flush=True)


if __name__ == "__main__":
    main()
