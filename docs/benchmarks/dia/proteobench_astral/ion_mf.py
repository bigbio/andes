"""ion_mf.py <trace quant_dir> <dia_quant.parquet> <out_dir> [arm ...]: matched-filter quantities on
the per-ion traces of an experimental pass-2 table (list column quant_ion_trace, each ion's
intensity over the stored apex +- 8 cycles; branch exp/ion-traces).

Every arm sums the study's 8 ions above background, floored at 0 per cycle, and centres each run
on the largest 8-ion sum within +- 2 cycles of the stored apex using the run's own 8 best
co-eluting ions (rc8run of ion_bounds.py, finalize's window since 28029350). The arms differ in how
the cycles around that apex are weighted:

  rc8run   1 over the apex +- 2 (finalize)
  mfH      over the apex +- H, the precursor's mean elution profile: each run's 8-ion profile
           divided by its sum, averaged over the precursor's runs. The same weights serve every
           run of the precursor, so its ratios keep one definition; a cycle where the peptide
           has little signal adds little noise or interference.
  mfH_box  the mean profile's half-maximum extent (no weights), for comparison
  g3       a Gaussian through the log of the 3 cycles around the apex (continuous apex, height
           and width per run), area = height x width x sqrt(2 pi)
  g3c      the same apex and height with the precursor's median width over its runs, so the
           area depends less on where the run's cycles fall on its peak
  g5c      height fitted by least squares over the apex +- 2 with that apex and median width
  capsigK  each of the 8 ions capped per cycle at what the other ions predict for it plus K
           times its noise: w_j x ref(t) + K sigma_j, where w_j is the ion's median share of the
           8 ions' area over the precursor's runs, ref(t) the per-cycle median over the ions of
           y_j(t) / w_j, and sigma_j the ion's noise in the run (1.4826 x the MAD of its trace
           over the cycles at least 4 from the apex). Meant to cut only excess the noise cannot
           explain; measured, it is biased low like the plain cap (README section 5).

Normalisation and the quick score are those of ion_arms.py; rt_norm.py applies finalize's
normalisation to an arm's table.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_bounds as ib  # noqa: E402
import ion_traces as it  # noqa: E402

MID, HALF, N_SEL, W_RUN = it.MID, it.HALF, it.N_SEL, ib.W_RUN


def per_precursor(a, b, c, tr):
    out = {}
    with np.errstate(all="ignore"):
        mc = np.nanmedian(np.where(np.isnan(a), np.nan, c), axis=0)
    mc = np.where(np.isnan(mc), -np.inf, mc)
    sel = np.argsort(-mc, kind="stable")[:N_SEL]
    sel = sel[np.isfinite(mc[sel])]
    if len(sel) == 0:
        return out
    y12 = tr - np.nan_to_num(b)[:, :, None]
    y12 = np.where(np.isnan(y12), 0.0, np.maximum(y12, 0.0))
    s = y12[:, sel, :].sum(1)
    n, L = s.shape
    cr = np.where(np.isnan(a) | np.isnan(c), -np.inf, c)
    loc = np.argsort(-cr, axis=1, kind="stable")[:, :N_SEL]
    okr = np.take_along_axis(np.isfinite(cr), loc, axis=1)
    s8r = (np.take_along_axis(y12, loc[:, :, None], axis=1) * okr[:, :, None]).sum(1)
    apex = np.array([MID - HALF + int(np.argmax(s8r[r, MID - HALF:MID + HALF + 1])) for r in range(n)])

    def aligned(h):
        m = np.zeros((n, 2 * h + 1))
        for r in range(n):
            lo, hi = apex[r] - h, apex[r] + h
            a_, b_ = max(lo, 0), min(hi, L - 1)
            m[r, a_ - lo:b_ - lo + 1] = s[r, a_:b_ + 1]
        return m

    def pos(v):
        v = np.asarray(v, float)
        return np.where(v > 0, v, np.nan)

    out["rc8run"] = pos(aligned(W_RUN).sum(1))
    for h in (3, 4, 6):
        m = aligned(h)
        tot = m.sum(1, keepdims=True)
        with np.errstate(all="ignore"):
            shape = np.nanmean(np.where(tot > 0, m / tot, np.nan), axis=0)
        if not np.isfinite(shape).all() or shape.max() <= 0:
            out[f"mf{h}"] = out["rc8run"]
            out[f"mf{h}_box"] = out["rc8run"]
            continue
        out[f"mf{h}"] = pos(m @ shape)
        out[f"mf{h}_box"] = pos(m[:, shape >= shape.max() / 2].sum(1))
    m = aligned(W_RUN)
    y0, y1, y2 = m[:, W_RUN - 1], m[:, W_RUN], m[:, W_RUN + 1]
    with np.errstate(all="ignore"):
        l0, l1, l2 = np.log(y0), np.log(y1), np.log(y2)
        curv = l0 - 2 * l1 + l2
        ok = (y0 > 0) & (y1 > 0) & (y2 > 0) & (curv < 0)
        mu = np.where(ok, 0.5 * (l0 - l2) / curv, np.nan)
        sig = np.where(ok, np.sqrt(-1.0 / curv), np.nan)
        h = np.where(ok, np.exp(l1 + mu * mu / (2 * sig * sig)), np.nan)
    root = np.sqrt(2 * np.pi)
    box = out["rc8run"]
    out["g3"] = np.where(ok, h * sig * root, box)
    sc = np.nanmedian(sig) if np.isfinite(sig).any() else np.nan
    if np.isfinite(sc):
        with np.errstate(all="ignore"):
            ys = np.stack([y0, y1, y2], 1)
            t = np.array([-1.0, 0.0, 1.0])[None, :] - mu[:, None]
            hc = np.exp(np.nanmean(np.log(ys) + t * t / (2 * sc * sc), axis=1))
            t5 = np.arange(-W_RUN, W_RUN + 1)[None, :] - mu[:, None]
            g = np.exp(-t5 * t5 / (2 * sc * sc))
            h5 = (m * g).sum(1) / (g * g).sum(1)
        out["g3c"] = np.where(ok, hc * sc * root, box)
        out["g5c"] = np.where(ok, h5 * sc * root, box)
    else:
        out["g3c"] = box
        out["g5c"] = box
    for k in ("g3", "g3c", "g5c"):
        out[k] = pos(out[k])
    ys = np.zeros((n, len(sel), 2 * W_RUN + 1))
    sig_n = np.zeros((n, len(sel)))
    raw = tr[:, sel, :] - np.nan_to_num(b[:, sel])[:, :, None]
    for r in range(n):
        lo, hi = apex[r] - W_RUN, apex[r] + W_RUN
        a_, b_ = max(lo, 0), min(hi, L - 1)
        ys[r, :, a_ - lo:b_ - lo + 1] = y12[r][sel][:, a_:b_ + 1]
        far = np.abs(np.arange(L) - apex[r]) >= 4
        with np.errstate(all="ignore"):
            v = raw[r][:, far]
            med = np.nanmedian(v, axis=1, keepdims=True)
            sig_n[r] = 1.4826 * np.nanmedian(np.abs(v - med), axis=1)
    sig_n = np.nan_to_num(sig_n)
    area = ys.sum(2)
    tot = area.sum(1, keepdims=True)
    with np.errstate(all="ignore"):
        w = np.nan_to_num(np.nanmedian(np.where(tot > 0, area / tot, np.nan), axis=0))
    if (w > 0).any():
        wpos = np.where(w > 0, w, np.nan)
        with np.errstate(all="ignore"):
            ref = np.nanmedian(ys / wpos[None, :, None], axis=1)
        expect = np.nan_to_num(w[None, :, None] * ref[:, None, :])
        for kk in (2, 3):
            capped = np.minimum(ys, expect + kk * sig_n[:, :, None])
            out[f"capsig{kk}"] = pos(np.maximum(capped, 0).sum((1, 2)))
    else:
        for kk in (2, 3):
            out[f"capsig{kk}"] = out["rc8run"]
    return out


if __name__ == "__main__":
    it.load_run = ib.load_run
    it.per_precursor = per_precursor
    it.main()
