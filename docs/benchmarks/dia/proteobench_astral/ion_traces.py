"""ion_traces.py <quant_dir> <dia_quant.parquet> <out_dir> [arm ...]: quantity arms from the
per-ion traces of an experimental pass-2 table (list column quant_ion_trace: each ion's intensity
over the apex +- 8 cycles, NaN where a cycle is not traced; branch exp/ion-traces).

Every arm uses the study's ion choice of finalize (the 8 of the 12 top predicted ions with the
highest median co-elution correlation over the precursor's reported runs) and differs in how a
run's quantity is taken from their traces. y = trace less the ion's background.

  xcorr8      summed y floored at 0 over the apex +- 2 (finalize; checked against the areas)
  hwH         the same over the apex +- H cycles (H = 1, 3, 4)
  capsum      each ion capped per cycle at its median share of the summed profile of the 8
              (interference above the shared elution profile is cut)
  capbest     the same with the best co-eluting ion's profile as the reference
  cmed        per cycle, the median over the 8 ions of y / w (w: the ion's median share of the
              8 ions' area over the reported runs), summed over the window and scaled by the sum
              of w: one interfered ion cannot move it
  cmedH       cmed over the apex +- H cycles

Normalisation, the quick score and the output files are those of ion_arms.py.
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import factors, pass2_path, quick, species  # noqa: E402

TRACE_W = 17
MID = TRACE_W // 2
HALF = 2
N_SEL = 8
MAX_IONS = 12


def load_run(qdir, stem, rows):
    t = pq.read_table(pass2_path(qdir, stem),
                      columns=["peptide", "charge", "decoy", "quant_frag", "quant_ion_area",
                               "quant_ion_background", "quant_ion_corr", "quant_ion_trace"])
    t = t.filter(pc.invert(t["decoy"]))
    keys = pd.DataFrame({"peptide": t["peptide"].to_numpy(zero_copy_only=False),
                         "charge": t["charge"].to_numpy(), "quant_frag": t["quant_frag"].to_numpy(zero_copy_only=False)})
    keys["ix"] = np.arange(len(keys))
    m = keys.merge(rows[["peptide", "charge", "quantity_frag"]], on=["peptide", "charge"], how="inner")
    m = m[np.isclose(m.quant_frag.fillna(-1), m.quantity_frag.fillna(-1), rtol=1e-9)]
    m = m.drop_duplicates(["peptide", "charge"])
    sub = t.take(pa.array(m.ix.values))
    n = len(sub)
    area = np.full((n, MAX_IONS), np.nan, np.float32)
    bg = np.full((n, MAX_IONS), np.nan, np.float32)
    corr = np.full((n, MAX_IONS), np.nan, np.float32)
    tr = np.full((n, MAX_IONS, TRACE_W), np.nan, np.float32)
    lens = pc.list_value_length(sub["quant_ion_area"]).to_numpy(zero_copy_only=False)
    tlens = pc.list_value_length(sub["quant_ion_trace"]).to_numpy(zero_copy_only=False)
    if not np.array_equal(tlens, lens * TRACE_W):
        raise SystemExit(f"{stem}: trace lengths are not {TRACE_W} x ions")
    row = np.repeat(np.arange(n), lens)
    col = np.concatenate([np.arange(k) for k in lens]) if n else np.array([], int)
    flat = lambda c: pc.list_flatten(sub[c]).to_numpy(zero_copy_only=False)
    area[row, col] = flat("quant_ion_area")
    bg[row, col] = flat("quant_ion_background")
    corr[row, col] = flat("quant_ion_corr")
    tr[row, col, :] = flat("quant_ion_trace").reshape(-1, TRACE_W)
    return m[["peptide", "charge"]].reset_index(drop=True), area, bg, corr, tr


def window(h):
    return slice(MID - h, MID + h + 1)


def per_precursor(a, b, c, tr):
    """a, b, c: runs x ions; tr: runs x ions x cycles -> arm -> per-run quantity."""
    out = {}
    with np.errstate(all="ignore"):
        mc = np.nanmedian(np.where(np.isnan(a), np.nan, c), axis=0)
    mc = np.where(np.isnan(mc), -np.inf, mc)
    sel = np.argsort(-mc, kind="stable")[:N_SEL]
    sel = sel[np.isfinite(mc[sel])]
    if len(sel) == 0:
        return out
    y = tr[:, sel, :] - np.nan_to_num(b[:, sel])[:, :, None]
    yp = np.where(np.isnan(y), 0.0, np.maximum(y, 0.0))

    def pos(v):
        return np.where(v > 0, v, np.nan)

    out["xcorr8"] = pos(yp[:, :, window(HALF)].sum((1, 2)))
    out["area8"] = pos(np.where(a[:, sel] > 0, a[:, sel], 0).sum(1))
    for h in (1, 3, 4, 6, 8):
        out[f"hw{h}"] = pos(yp[:, :, window(h)].sum((1, 2)))
    y0 = np.nan_to_num(y)
    for h in (2, 3, 4, 6):
        ion = y0[:, :, window(h)].sum(2)
        out[f"nf{h}"] = pos(np.maximum(ion, 0).sum(1))
        out[f"nfp{h}"] = pos(ion.sum(1))
    w = window(HALF)
    with np.errstate(all="ignore"):
        ref = yp[:, :, w].sum(1, keepdims=True)
        share = np.nanmedian(np.where(ref > 0, yp[:, :, w] / ref, np.nan), axis=2, keepdims=True)
        out["capsum"] = pos(np.minimum(yp[:, :, w], np.nan_to_num(share) * ref).sum((1, 2)))
        best = yp[:, :1, w]
        share_b = np.nanmedian(np.where(best > 0, yp[:, :, w] / best, np.nan), axis=2, keepdims=True)
        out["capbest"] = pos(np.minimum(yp[:, :, w], np.nan_to_num(share_b) * best).sum((1, 2)))
        tot = np.where(a[:, sel] > 0, a[:, sel], 0).sum(1, keepdims=True)
        wt = np.nanmedian(np.where(tot > 0, np.where(a[:, sel] > 0, a[:, sel], 0) / tot, np.nan), axis=0)
    ok = wt > 0
    if ok.sum() >= 3:
        for h, name in ((HALF, "cmed"), (1, "cmed1"), (3, "cmed3")):
            ww = window(h)
            yy = np.where(np.isnan(y[:, ok, ww]), np.nan, y[:, ok, ww]) / wt[ok][None, :, None]
            with np.errstate(all="ignore"):
                est = np.nanmedian(yy, axis=1)
            out[name] = pos(np.nansum(np.maximum(est, 0), axis=1) * wt[ok].sum())
    else:
        for name in ("cmed", "cmed1", "cmed3"):
            out[name] = out["xcorr8"]
    if ok.sum() >= 3:
        for h in (HALF, 4):
            ar = yp[:, :, window(h)].sum(2)[:, ok]
            with np.errstate(all="ignore"):
                lvl = np.median(ar / wt[ok][None, :], axis=1, keepdims=True)
            for cap in (1.5, 2.0, 3.0):
                capped = np.minimum(ar, cap * lvl * wt[ok][None, :])
                tot = capped.sum(1) + yp[:, ~ok][:, :, window(h)].sum((1, 2))
                out[f"wcap{cap:g}_h{h}"] = pos(tot)
    return out


def main():
    qdir, src, out = sys.argv[1:4]
    only = set(sys.argv[4:])
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    rep["species"] = rep.proteins.map(species)
    keys, A, B, C, T, R = [], [], [], [], [], []
    for ri, stem in enumerate(runs):
        rows = rep[rep.filename == stem]
        k, a, b, c, tr = load_run(qdir, stem, rows)
        print(f"{stem}: {len(rows)} reported rows, {len(k)} joined", flush=True)
        keys.append(k)
        A.append(a); B.append(b); C.append(c); T.append(tr); R.append(np.full(len(k), ri))
    keys = pd.concat(keys, ignore_index=True)
    A, B, C, T, R = (np.concatenate(v) for v in (A, B, C, T, R))
    w = window(HALF)
    chk = np.nansum(np.maximum(T[:, :, w] - np.nan_to_num(B)[:, :, None], 0), axis=2)
    good = A > 0
    rel = np.abs(chk[good] / A[good] - 1)
    print(f"trace window sums reproduce the areas: {int((rel < 1e-3).sum())} of {good.sum()} ions within 1e-3 "
          f"(median rel {np.median(rel):.2e})", flush=True)
    arms = {}
    for (pep, z), ix in keys.groupby(["peptide", "charge"], sort=False).indices.items():
        res = per_precursor(A[ix], B[ix], C[ix], T[ix])
        rr = [runs[i] for i in R[ix]]
        for arm, v in res.items():
            if only and arm not in only:
                continue
            arms.setdefault(arm, []).extend(zip(rr, [pep] * len(rr), [z] * len(rr), v))
    keep = [c for c in rep.columns if c != "species"]
    for arm, vals in arms.items():
        q = pd.DataFrame(vals, columns=["filename", "peptide", "charge", "q"])
        e = rep.drop(columns=["quantity", "quantity_normalized"]).merge(q, on=["filename", "peptide", "charge"], how="left")
        e["quantity"] = e.q.where(e.q > 0)
        e = e.drop(columns=["q"])
        f = factors(e, "quantity", runs)
        e["quantity_normalized"] = e.quantity / e.filename.map(f)
        n, med, by, cv = quick(e, "quantity_normalized", runs)
        print(f"{arm:12s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  "
              f"E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f}", flush=True)
        pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{arm}.dia_quant.parquet"))


if __name__ == "__main__":
    main()
