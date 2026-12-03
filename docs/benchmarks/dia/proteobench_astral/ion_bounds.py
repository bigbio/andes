"""ion_bounds.py <quant_dir> <dia_quant.parquet> <out_dir> [arm ...]: integration-boundary arms on
the per-ion traces of an experimental pass-2 table (list column quant_ion_trace, each ion's
intensity over the stored apex +- 8 cycles; branch exp/ion-traces).

Every arm sums the study's 8 ions (finalize's choice) above background and floored at 0 per
cycle, as ion_traces.py does, and differs only in the window of each run. W = 2 is the runs'
learned half-width; e is a half-maximum half-width (cycles, interpolated) of a summed profile,
and k = W / its median over the reported rows (so a typical row keeps W).

  xcorr8        stored apex +- W (finalize)
  rc            apex moved to the largest 8-ion sum within +- W of the stored apex
  cw            stored apex +- k x (median e over the precursor's runs): a consensus width
  cwlr          the same with left and right extents separately
  cwbest        the width of the precursor's most intense run
  own           each run's own extents
  cwrc          rc and cw together
  cwmax         cw, never narrower than W
  cwrc_h4       cwrc with the width at most 4 cycles
  rc12 / cwrc12 centre and width from the 12 stored ions instead of the 8
  cwsym         cw from the profile folded about the apex (what nested window areas give)
  rc8run        apex moved onto the run's own 8 best co-eluting ions (pass-2 correlations)
  cwrc8run_h4   rc8run with a consensus width at most 4 cycles
  cwsym_rc8run  rc8run with the folded consensus width

Normalisation and the quick score are those of ion_arms.py; rt_norm.py applies finalize's
normalisation to an arm's table.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_traces as it  # noqa: E402

MID, HALF, N_SEL = it.MID, it.HALF, it.N_SEL
W_RUN = 2
STATS = []


def extents(s, p):
    """Half-maximum extents (cycles, interpolated) left and right of index p of profile s."""
    top = s[p]
    if not np.isfinite(top) or top <= 0:
        return np.nan, np.nan
    half = top / 2
    out = []
    for step in (-1, 1):
        j, prev = p + step, p
        e = np.nan
        while 0 <= j < len(s):
            if s[j] <= half:
                e = abs(prev - p) + (s[prev] - half) / max(s[prev] - s[j], 1e-30)
                break
            prev, j = j, j + step
        if np.isnan(e):
            e = float(abs(prev - p))
        out.append(e)
    return out[0], out[1]


def integrate(yp, p, lo, hi):
    a, b = max(p - lo, 0), min(p + hi, len(yp[0]) - 1)
    return yp[:, a:b + 1].sum()


def per_precursor(a, b, c, tr):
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
    s = yp.sum(1)
    n = len(s)
    ext = np.array([extents(s[r], MID) for r in range(n)])
    rc = np.array([MID - HALF + int(np.argmax(s[r, MID - HALF:MID + HALF + 1])) for r in range(n)])
    ext_rc = np.array([extents(s[r], rc[r]) for r in range(n)])
    STATS.append(np.nanmean(ext, axis=1))

    def pos(v):
        v = np.asarray(v, float)
        return np.where(v > 0, v, np.nan)

    k = it.K
    clip = lambda e: int(np.clip(np.rint(k * e), 1, MID)) if np.isfinite(e) else W_RUN
    out["xcorr8"] = pos([integrate(yp[r], MID, W_RUN, W_RUN) for r in range(n)])
    out["rc"] = pos([integrate(yp[r], rc[r], W_RUN, W_RUN) for r in range(n)])
    with np.errstate(all="ignore"):
        e_med = np.nanmedian(ext.mean(1))
        l_med, r_med = np.nanmedian(ext[:, 0]), np.nanmedian(ext[:, 1])
        e_rc = np.nanmedian(ext_rc.mean(1))
    best = int(np.argmax(s[:, MID]))
    out["cw"] = pos([integrate(yp[r], MID, clip(e_med), clip(e_med)) for r in range(n)])
    out["cwlr"] = pos([integrate(yp[r], MID, clip(l_med), clip(r_med)) for r in range(n)])
    out["cwbest"] = pos([integrate(yp[r], MID, clip(ext[best].mean()), clip(ext[best].mean())) for r in range(n)])
    out["own"] = pos([integrate(yp[r], MID, clip(ext[r, 0]), clip(ext[r, 1])) for r in range(n)])
    out["cwrc"] = pos([integrate(yp[r], rc[r], clip(e_rc), clip(e_rc)) for r in range(n)])
    out["cwmax"] = pos([integrate(yp[r], MID, max(W_RUN, clip(e_med)), max(W_RUN, clip(e_med))) for r in range(n)])
    clip4 = lambda e: min(clip(e), 4)
    out["cwrc_h4"] = pos([integrate(yp[r], rc[r], clip4(e_rc), clip4(e_rc)) for r in range(n)])
    all_ions = np.where(np.isnan(a), False, True)
    y12 = tr - np.nan_to_num(b)[:, :, None]
    y12 = np.where(np.isnan(y12) | ~all_ions[:, :, None], 0.0, np.maximum(y12, 0.0))
    s12 = y12.sum(1)
    rc12 = np.array([MID - HALF + int(np.argmax(s12[r, MID - HALF:MID + HALF + 1])) for r in range(n)])
    ext12 = np.array([extents(s12[r], rc12[r]) for r in range(n)])
    with np.errstate(all="ignore"):
        e12 = np.nanmedian(ext12.mean(1))
    out["cwrc12"] = pos([integrate(yp[r], rc12[r], clip4(e12), clip4(e12)) for r in range(n)])
    out["rc12"] = pos([integrate(yp[r], rc12[r], W_RUN, W_RUN) for r in range(n)])
    with np.errstate(all="ignore"):
        es = np.nanmedian([sym_extent(s[r]) for r in range(n)])
    ws = int(np.clip(np.rint(it.K_SYM * es), 1, 4)) if np.isfinite(es) else W_RUN
    out["cwsym"] = pos([integrate(yp[r], MID, ws, ws) for r in range(n)])
    cr = np.where(np.isnan(a) | np.isnan(c), -np.inf, c)
    loc = np.argsort(-cr, axis=1, kind="stable")[:, :N_SEL]
    y8r = np.take_along_axis(y12, loc[:, :, None], axis=1)
    okr = np.take_along_axis(np.isfinite(cr), loc, axis=1)
    s8r = (y8r * okr[:, :, None]).sum(1)
    rcr = np.array([MID - HALF + int(np.argmax(s8r[r, MID - HALF:MID + HALF + 1])) for r in range(n)])
    extr = np.array([extents(s8r[r], rcr[r]) for r in range(n)])
    with np.errstate(all="ignore"):
        er = np.nanmedian(extr.mean(1))
    out["rc8run"] = pos([integrate(yp[r], rcr[r], W_RUN, W_RUN) for r in range(n)])
    out["cwrc8run_h4"] = pos([integrate(yp[r], rcr[r], clip4(er), clip4(er)) for r in range(n)])
    sym_r = np.array([sym_extent(np.roll(s[r], MID - rcr[r])) for r in range(n)])
    with np.errstate(all="ignore"):
        esr = np.nanmedian(sym_r)
    wsr = int(np.clip(np.rint(it.K_SYM * esr), 1, 4)) if np.isfinite(esr) else W_RUN
    out["cwsym_rc8run"] = pos([integrate(yp[r], rcr[r], wsr, wsr) for r in range(n)])
    return out


def sym_extent(s, hmax=4):
    """Half-max half-width of the profile folded about the apex, from what nested window
    areas give: p(0) = s[MID], p(h) = (s[MID-h] + s[MID+h]) / 2."""
    p = [s[MID]] + [(s[MID - h] + s[MID + h]) / 2 for h in range(1, hmax + 1)]
    if not p[0] > 0:
        return np.nan
    half = p[0] / 2
    for h in range(1, hmax + 1):
        if p[h] <= half:
            return (h - 1) + (p[h - 1] - half) / max(p[h - 1] - p[h], 1e-30)
    return float(hmax)


SYM_ALL = []


def calibrate(qdir, src):
    """k = W_RUN / median half-max half-width of the summed 8-ion profile over the reported rows
    (every tenth row of each run); also sets it.K_SYM for the folded profile."""
    import pyarrow.parquet as pq
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    e_all = []
    for stem in runs:
        _, a, b, c, tr = it.load_run(qdir, stem, rep[rep.filename == stem])
        y = np.where(np.isnan(tr), 0.0, np.maximum(tr - np.nan_to_num(b)[:, :, None], 0.0))
        corr = np.where(np.isnan(a), -np.inf, np.nan_to_num(c, nan=-np.inf))
        sel = np.argsort(-corr, axis=1)[:, :N_SEL]
        s = np.take_along_axis(y, sel[:, :, None], axis=1).sum(1)
        e = np.array([np.mean(extents(row, MID)) for row in s[::10]])
        e_all.append(e[np.isfinite(e)])
        es = np.array([sym_extent(row) for row in s[::10]])
        SYM_ALL.append(es[np.isfinite(es)])
    e_all = np.concatenate(e_all)
    es_all = np.concatenate(SYM_ALL)
    it.K_SYM = W_RUN / float(np.median(es_all))
    print(f"symmetric half-width: median {np.median(es_all):.3f}; k_sym = {it.K_SYM:.3f}", flush=True)
    med = float(np.median(e_all))
    print(f"half-max half-width of summed profile: median {med:.3f} cycles "
          f"(q25 {np.quantile(e_all, .25):.3f}, q75 {np.quantile(e_all, .75):.3f}); k = {W_RUN / med:.3f}", flush=True)
    return W_RUN / med


def load_run(qdir, stem, rows):
    """ion_traces.load_run, joined with ion_arms.match_rows (finalize may have rebuilt
    quantity_frag from the study's ion choice)."""
    import pandas as pd
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from ion_arms import match_rows
    path = it.pass2_path(qdir, stem)
    t = pq.read_table(path, columns=["peptide", "charge", "decoy", "xfer", "quant_frag", "quant_ion_area",
                                     "quant_ion_background", "quant_ion_corr", "quant_ion_trace"])
    t = t.filter(pc.invert(t["decoy"]))
    d = pd.DataFrame({"peptide": t["peptide"].to_numpy(zero_copy_only=False), "charge": t["charge"].to_numpy(),
                      "quant_frag": t["quant_frag"].to_numpy(zero_copy_only=False),
                      "xfer": t["xfer"].to_numpy(zero_copy_only=False)})
    d["ix"] = np.arange(len(d))
    m = match_rows(d, rows)
    sub = t.take(pa.array(m.ix.values))
    n, W, M = len(sub), it.TRACE_W, it.MAX_IONS
    area = np.full((n, M), np.nan, np.float32)
    bg = np.full((n, M), np.nan, np.float32)
    corr = np.full((n, M), np.nan, np.float32)
    tr = np.full((n, M, W), np.nan, np.float32)
    lens = pc.list_value_length(sub["quant_ion_area"]).to_numpy(zero_copy_only=False)
    row = np.repeat(np.arange(n), lens)
    col = np.concatenate([np.arange(k) for k in lens]) if n else np.array([], int)
    flat = lambda c: pc.list_flatten(sub[c]).to_numpy(zero_copy_only=False)
    area[row, col] = flat("quant_ion_area")
    bg[row, col] = flat("quant_ion_background")
    corr[row, col] = flat("quant_ion_corr")
    tr[row, col, :] = flat("quant_ion_trace").reshape(-1, W)
    return m[["peptide", "charge"]].reset_index(drop=True), area, bg, corr, tr


if __name__ == "__main__":
    it.load_run = load_run
    it.K = calibrate(sys.argv[1], sys.argv[2])
    it.per_precursor = per_precursor
    it.main()
    st = np.concatenate(STATS)
    print(f"per-run half-width over precursors: median {np.nanmedian(st):.3f}", flush=True)
