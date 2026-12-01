"""ion_mix.py <quant_dir> <dia_quant.parquet> <out_dir>: quantity arms from the experimental joint
mixture of branch exp/ion-mix (pass2/mixture.rs).

Needs the mixture sidecar of that branch's `quant extract` (<quant_dir>/dia_pass2/xfer/<stem>.mix.tsv:
per kept target row and candidate set the fitted amplitude and the deconvolved ion areas, in the order
of the per-ion quantity columns). Candidate sets: tgt (every target row with a quantity window),
conf (confident and transferred targets), all (targets and decoys).

  exclmaj      finalize's ion choice and areas (checked against quantity_frag)
  <set>_area   exclmaj's ions, deconvolved areas
  <set>_x8     the 8 ions by median correlation (xcorr8), deconvolved areas
  <set>_sel    exclmaj's ranking with the mixture's own share (deconvolved over plain area, median
               over the runs below one half: ranked last), plain areas
  <set>_med    exclmaj's ions, plain areas times the ion's median own share over the runs
  <set>_medsel <set>_sel's ions, plain areas times the ion's median own share over the runs
  <set>_amp    the fitted amplitude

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
import ion_share as ish  # noqa: E402

SETS = ["tgt", "conf", "all"]
N_SEL = 8


def load(qdir, stem, rows):
    m = ish.load(qdir, stem, rows)
    flags, partners = ish.shared_flags(m)
    m["shared"] = flags
    m["own"] = ish.own_shares(m, partners)
    sc = pd.read_csv(os.path.join(qdir, "dia_pass2", "xfer", stem + ".mix.tsv"), sep="\t")
    for s in SETS:
        sc[f"area_{s}"] = sc[f"area_{s}"].map(lambda v: np.array(str(v).split(","), float))
    sc = sc.drop_duplicates(["peptide", "charge", "xfer"]).rename(columns={"xfer": "xfer_mix"})
    m = m.merge(sc, left_on=["peptide", "charge", "xfer_i"], right_on=["peptide", "charge", "xfer_mix"], how="left")
    n_area = m.quant_ion_area.map(len)
    for s in SETS:
        ok = m[f"area_{s}"].map(lambda v: isinstance(v, np.ndarray)) & (m[f"area_{s}"].map(
            lambda v: len(v) if isinstance(v, np.ndarray) else -1) == n_area)
        m[f"area_{s}"] = [v if k else np.full(n, np.nan) for v, k, n in zip(m[f"area_{s}"], ok, n_area)]
    print(f"{stem}: {len(m)} rows, {int(m.amp_tgt.isna().sum())} without mixture", flush=True)
    return m


def ranked(mc, last):
    return np.asarray(sorted(np.flatnonzero(np.isfinite(mc)), key=lambda j: (last[j], -mc[j]))[:N_SEL], int)


def main():
    qdir, src, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    per_run = {stem: load(qdir, stem, rep[rep.filename == stem]) for stem in runs}
    keyed = {stem: {(p, z): i for i, (p, z) in enumerate(zip(m.peptide, m.charge))} for stem, m in per_run.items()}
    sel = {}
    for key in sorted(set().union(*[set(k) for k in keyed.values()])):
        A, C, O, M = [], [], [], {s: [] for s in SETS}
        for stem in runs:
            i = keyed[stem].get(key)
            if i is None:
                continue
            m = per_run[stem]
            a = np.asarray(m.quant_ion_area[i], float)
            if len(a) == 0:
                continue
            A.append(a); C.append(np.asarray(m.quant_ion_corr[i], float))
            ow = m.own[i]
            O.append(ow if len(ow) == len(a) else np.ones(len(a)))
            for s in SETS:
                d = m[f"area_{s}"][i]
                with np.errstate(all="ignore"):
                    M[s].append(np.where(a > 0, np.minimum(d / a, 1.0), 1.0))
        if not A:
            continue
        n = max(len(a) for a in A)
        pad = lambda v, f: np.array([np.r_[x, np.full(n - len(x), f)] for x in v])
        Ap, Cp = pad(A, np.nan), pad(C, np.nan)
        with np.errstate(all="ignore"):
            mc = np.nanmedian(np.where(np.isnan(Ap), np.nan, Cp), axis=0)
            Op = pad(O, np.nan)
            Op = np.where(np.isnan(Ap), np.nan, np.where(np.isnan(Op), 0.0, Op))
            maj = ~(np.nanmedian(Op, axis=0) >= 0.5)
        mc = np.where(np.isnan(mc), -np.inf, mc)
        x8 = np.argsort(-mc, kind="stable")[:N_SEL]
        sel[key] = {"exclmaj": ranked(mc, maj), "xcorr8": x8[np.isfinite(mc[x8])]}
        for s in SETS:
            with np.errstate(all="ignore"):
                Ms = pad(M[s], np.nan)
                Ms = np.where(np.isnan(Ap), np.nan, np.where(np.isnan(Ms), 1.0, Ms))
                ms = np.nanmedian(Ms, axis=0)
                fm = ~(ms >= 0.5)
            sel[key][f"{s}_sel"] = ranked(mc, fm)
            sel[key][f"{s}_share"] = np.where(np.isfinite(ms), np.clip(ms, 0.0, 1.0), 1.0)
    kinds = ("area", "x8", "sel", "amp", "med", "medsel")
    arms = ["exclmaj"] + [f"{s}_{k}" for s in SETS for k in kinds]
    vals = {a: [] for a in arms}
    for stem in runs:
        m = per_run[stem]
        for i, key in enumerate(zip(m.peptide, m.charge)):
            a = np.asarray(m.quant_ion_area[i], float)
            row = (stem, key[0], key[1])
            if key not in sel or len(a) == 0:
                for arm in arms:
                    vals[arm].append(row + (np.nan,))
                continue
            pos = np.where(a > 0, a, 0.0)

            def total(v, s):
                s = s[s < len(v)]
                v = np.where(np.isfinite(v) & (v > 0), v, 0.0)
                return v[s].sum() if len(s) and (a[s] > 0).any() else np.nan
            vals["exclmaj"].append(row + (total(pos, sel[key]["exclmaj"]),))
            for s in SETS:
                d = np.asarray(m[f"area_{s}"][i], float)
                vals[f"{s}_area"].append(row + (total(d, sel[key]["exclmaj"]),))
                vals[f"{s}_x8"].append(row + (total(d, sel[key]["xcorr8"]),))
                vals[f"{s}_sel"].append(row + (total(pos, sel[key][f"{s}_sel"]),))
                sh = sel[key][f"{s}_share"][:len(pos)]
                vals[f"{s}_med"].append(row + (total(pos * sh, sel[key]["exclmaj"]),))
                vals[f"{s}_medsel"].append(row + (total(pos * sh, sel[key][f"{s}_sel"]),))
                amp = m[f"amp_{s}"][i]
                vals[f"{s}_amp"].append(row + (amp if np.isfinite(amp) and amp > 0 else np.nan,))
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
        print(f"{arm:12s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  "
              f"E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f}", flush=True)
        pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{arm}.dia_quant.parquet"))


if __name__ == "__main__":
    main()
