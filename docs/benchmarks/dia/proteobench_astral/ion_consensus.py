"""ion_consensus.py <quant_dir> <dia_quant.parquet> <out_dir> [arm ...]: ion choice by the ions'
agreement across runs, from the per-ion areas of the pass-2 tables.

An ion that carries another peptide's signal in some runs changes its share of the precursor's
summed signal from run to run, while a clean ion keeps its share up to noise. The influence of ion
j on a set S of ions is the standard deviation over the precursor's runs of
log2(sum over S) - log2(sum over S without j): zero when j's share is the same in every run, and
small for a weak ion whatever its noise, so it measures what j does to the precursor's profile.
Only areas above 0 are summed (finalize's rule), and a precursor needs 3 runs to be judged.

  xcorr8      the study's 8 best co-eluting ions (finalize; checked against quantity_frag)
  xcorr7      the 7 best co-eluting ions (the control for dropping one ion)
  drop1       xcorr8 less its most influential ion
  drop2       xcorr8 less its 2 most influential ions, one at a time
  pool10      the 10 best co-eluting ions less the 2 most influential, one at a time
  pool12      the 12 stored ions less the 4 most influential, one at a time
  outl        xcorr8 less every ion whose influence is above 3 times the median influence of the
              8 (one at a time, at most 4 dropped)

Normalisation (median level) and the quick score are those of ion_arms.py; rt_norm.py applies
finalize's normalisation to an arm's table.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_arms as ia  # noqa: E402


def influence(A, sel):
    """Influence of each ion of `sel` on the summed profile of `sel` (A: runs x ions, 0 where no
    area above 0)."""
    S = A[:, sel].sum(1)
    out = np.zeros(len(sel))
    if len(sel) < 2 or A.shape[0] < 3:
        return out
    with np.errstate(all="ignore"):
        for k, j in enumerate(sel):
            rest = S - A[:, j]
            ok = (S > 0) & (rest > 0)
            if ok.sum() >= 3:
                out[k] = np.std(np.log2(S[ok]) - np.log2(rest[ok]))
    return out


def drop(A, sel, n, rule=None):
    sel = list(sel)
    for _ in range(n):
        if len(sel) <= 3:
            break
        inf = influence(A, sel)
        k = int(np.argmax(inf))
        if not inf[k] > 0 or (rule is not None and not rule(inf, k)):
            break
        sel.pop(k)
    return sel


def per_precursor(a, c, b):
    n_runs, n_ions = a.shape
    pos = a > 0
    A = np.where(pos, a, 0.0)
    with np.errstate(all="ignore"):
        mc = np.nanmedian(np.where(np.isnan(a), np.nan, c), axis=0)
    mc = np.where(np.isnan(mc), -np.inf, mc)
    order = np.argsort(-mc, kind="stable")

    def summed(sel):
        sel = np.asarray(sel, int)
        return np.where(pos[:, sel].any(1), A[:, sel].sum(1), np.nan)

    x8 = order[:8]
    out = {"xcorr8": summed(x8), "xcorr7": summed(order[:7])}
    out["drop1"] = summed(drop(A, x8, 1))
    out["drop2"] = summed(drop(A, x8, 2))
    out["pool10"] = summed(drop(A, order[:10], 2))
    out["pool12"] = summed(drop(A, order[:12], 4))
    out["outl"] = summed(drop(A, x8, 4, lambda inf, k: inf[k] > 3 * np.median(inf)))
    return out


if __name__ == "__main__":
    ia.per_precursor = per_precursor
    ia.NORMS = ("median",)
    ia.main()
