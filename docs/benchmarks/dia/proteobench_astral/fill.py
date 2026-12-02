"""fill.py <quant_dir> <dia_quant.parquet>: how much of the error comes from missing runs.

finalize reports a precursor's quantity only in the runs where it passes the reported q. A
precursor missing from some runs is missing more often where it is less abundant, so the mean of
the runs it is reported in is biased toward the other condition (compression). This script
quantifies the reported precursors in their unreported runs too, from the run's pass-2 row of the
same precursor (its own row, else its transfer row; the one with the higher p2_llr), with the
study's ion choice of finalize (the 8 ions with the highest median co-elution correlation over the
reported runs) and the run's normalisation factor at the row's apex RT (interpolated from
finalize's factors of the reported rows).

  reported   finalize's table as is
  fillK      precursors reported in at least K runs are quantified in every run with a pass-2 row
             (fill3 keeps the set of scored precursors; fill1 adds precursors)
  fillK.llrT the same, a filled row only when its p2_llr is at least T

Prints the quick score of ion_arms.py per arm.
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import match_rows, pass2_path, quick, species  # noqa: E402

STUDY_IONS = 8


def report(name, e, runs):
    n, med, by, cv = quick(e, "quantity_normalized", runs)
    print(f"{name:14s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  "
          f"E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f}", flush=True)


def main():
    qdir, src = sys.argv[1:3]
    rep = pq.read_table(src).to_pandas()
    rep["species"] = rep.proteins.map(species)
    runs = sorted(rep.filename.unique())
    report("reported", rep, runs)
    keys = rep[["peptide", "charge"]].drop_duplicates()
    n_rep = rep[rep.quantity > 0].groupby(["peptide", "charge"]).filename.nunique().rename("n_rep")
    cols = ["peptide", "charge", "decoy", "quant_frag", "p2_llr", "p2_rtstar", "quant_ion_area", "quant_ion_corr"]
    rows = []
    for stem in runs:
        path = pass2_path(qdir, stem)
        c = cols + (["xfer"] if "xfer" in pq.read_schema(path).names else [])
        t = pq.read_table(path, columns=c)
        t = t.filter(pc.invert(t["decoy"])).to_pandas()
        t = t.merge(keys, on=["peptide", "charge"], how="inner")
        mine = rep[rep.filename == stem]
        hit = match_rows(t, mine)[["peptide", "charge", "p2_llr", "p2_rtstar", "quant_ion_area", "quant_ion_corr"]]
        hit["reported"] = True
        done = mine[["peptide", "charge"]]
        rest = t.merge(done, on=["peptide", "charge"], how="left", indicator=True)
        rest = rest[rest._merge == "left_only"].sort_values("p2_llr", ascending=False)
        rest = rest.drop_duplicates(["peptide", "charge"])[hit.columns[:-1]]
        rest["reported"] = False
        r = pd.concat([hit, rest], ignore_index=True)
        r["filename"] = stem
        rows.append(r)
        print(f"{stem}: {len(hit)} reported rows joined of {len(mine)}, {len(rest)} rows to fill", flush=True)
    ions = pd.concat(rows, ignore_index=True)
    ions["k"] = ions.peptide + "/" + ions.charge.astype(str)
    sel = {}
    for k, g in ions[ions.reported].groupby("k", sort=False):
        n = max(len(v) for v in g.quant_ion_area)
        c = np.full((len(g), n), np.nan)
        a = np.full((len(g), n), np.nan)
        for i, (ar, co) in enumerate(zip(g.quant_ion_area, g.quant_ion_corr)):
            a[i, : len(ar)] = ar
            c[i, : len(co)] = co
        with np.errstate(all="ignore"):
            mc = np.nanmedian(np.where(np.isnan(a), np.nan, c), axis=0)
        mc = np.where(np.isnan(mc), -np.inf, mc)
        sel[k] = np.argsort(-mc, kind="stable")[:STUDY_IONS]

    def qty(k, ar):
        s = sel.get(k)
        if s is None:
            return np.nan
        v = np.asarray(ar, dtype=float)
        s = s[s < len(v)]
        p = v[s]
        p = p[p > 0]
        return float(p.sum()) if len(p) else np.nan

    ions["q"] = [qty(k, ar) for k, ar in zip(ions.k, ions.quant_ion_area)]
    chk = ions[ions.reported].merge(rep[["filename", "peptide", "charge", "quantity"]], on=["filename", "peptide", "charge"])
    rel = (chk.q / chk.quantity - 1).abs()
    print(f"reported rows reproduced: {int((rel < 1e-4).sum())} of {len(chk)}", flush=True)
    fac = rep.assign(f=rep.quantity / rep.quantity_normalized).merge(
        ions[ions.reported][["filename", "peptide", "charge", "p2_rtstar"]], on=["filename", "peptide", "charge"])
    fill = ions[~ions.reported & (ions.q > 0)].copy()
    fill["f"] = np.nan
    for stem in runs:
        f = fac[(fac.filename == stem) & fac.f.notna() & fac.p2_rtstar.notna()].sort_values("p2_rtstar")
        m = (fill.filename == stem).values
        x = fill.p2_rtstar.values[m]
        x = np.where(np.isnan(x), np.nanmedian(f.p2_rtstar), x)
        fill.loc[m, "f"] = np.interp(x, f.p2_rtstar.values, f.f.values)
    fill = fill.merge(n_rep, left_on=["peptide", "charge"], right_index=True)
    meta = rep.drop_duplicates(["peptide", "charge"])[["peptide", "charge", "proteins", "species"]]
    fill = fill.merge(meta, on=["peptide", "charge"])
    print(f"rows to fill with a quantity: {len(fill)}; p2_llr quartiles {np.nanpercentile(fill.p2_llr, [25, 50, 75]).round(2).tolist()}", flush=True)
    for kmin in (1, 3, 4):
        for llr in (None, 0.0, 2.0):
            f = fill[fill.n_rep >= kmin]
            if llr is not None:
                f = f[f.p2_llr >= llr]
            add = pd.DataFrame({
                "filename": f.filename, "peptide": f.peptide, "charge": f.charge, "proteins": f.proteins,
                "species": f.species, "quantity": f.q, "quantity_normalized": f.q / f.f,
                "evidence_type": "filled"})
            e = pd.concat([rep, add], ignore_index=True)
            name = f"fill{kmin}" + ("" if llr is None else f".llr{llr:g}")
            report(name, e, runs)


if __name__ == "__main__":
    main()
