"""ion_interf_diag.py <quant_dir> <dia_quant.parquet> <out_dir>: does evidence inside a run predict the
offset that the cross-run fit of ion_offset.py assigns to each ion?

The fit does not identify that offset: P + c and b - c s fit the same areas for any c, and the
fit's start picks one solution. rel is a relative offset under that convention, not
interference ground truth (README, 2026-11-30 (5)).

Each of a precursor's 8 quantity ions gets its relative interference rel = b / mean area and that
estimate's sampling variance given the fitted P, from the cross-run fit P[r] s[i] + b[i]. Only
ions whose sampling variance is below the study prior tau2 are scored. For each within-run
feature the script prints its Spearman
correlation with rel and the mean rel per feature quintile:

  corr_med    median over the runs of the ion's co-elution correlation (quant_ion_corr)
  corr_min    minimum over the runs of that correlation
  bg_frac     median over the runs of background / (area + background)
  pred_rank   the ion's rank in the predicted-intensity order of the pass-2 table (0 = most intense)
  share_dev   median over the runs of |log2(ion share in the run / ion's median share)| (a
              cross-run feature, for comparison)

A diagnostic only: no model is fitted, and these studies are benchmarks, not training data.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_arms as ia  # noqa: E402
import ion_offset as io  # noqa: E402

ROWS = []


def collect(a, c, b):
    n_runs, n_ions = a.shape
    pos = a > 0
    A = np.where(pos, a, 0.0)
    with np.errstate(all="ignore"):
        mc = np.nanmedian(np.where(np.isnan(a), np.nan, c), axis=0)
    mc = np.where(np.isnan(mc), -np.inf, mc)
    x8 = np.argsort(-mc, kind="stable")[:8]
    has = pos[:, x8].any(1)
    if has.sum() < 3:
        return {}
    sub = A[has][:, x8]
    obs = ~np.isnan(a[has][:, x8])
    P, s, _ = io.fit(sub, obs, True)
    rel, lev, scale, lo, ss, dof = io.intercepts(sub, obs, P)
    if not dof:
        return {}
    var = np.where(np.isfinite(lev), ss / dof * np.where(np.isfinite(lev), lev, 0.0), np.inf)
    with np.errstate(all="ignore"):
        cc = c[has][:, x8]
        bg = b[has][:, x8]
        frac = bg / (np.abs(a[has][:, x8]) + bg)
        share = sub / sub.sum(1, keepdims=True)
        dev = np.abs(np.log2(share / np.nanmedian(np.where(share > 0, share, np.nan), axis=0)))
        dev = np.where(np.isfinite(dev), dev, np.nan)
        for k, i in enumerate(x8):
            if not np.isfinite(var[k]):
                continue
            ROWS.append((rel[k], var[k], np.nanmedian(cc[:, k]), np.nanmin(cc[:, k]), np.nanmedian(frac[:, k]),
                         int(i), np.nanmedian(dev[:, k])))
    return {}


if __name__ == "__main__":
    ia.NORMS = ("median",)
    ia.per_precursor = collect
    ia.main()
    d = pd.DataFrame(ROWS, columns=["rel", "var", "corr_med", "corr_min", "bg_frac", "pred_rank", "share_dev"])
    rel, var = d.rel.values, d["var"].values
    t = float(np.median(rel ** 2))
    for _ in range(50):
        w = 1.0 / (var + t) ** 2
        t = max(float((w * (rel ** 2 - var)).sum() / w.sum()), 0.0)
    good = d[d["var"] < t]
    print(f"ions {len(d)}, tau2 {t:.4g}, well determined {len(good)} ({len(good) / len(d):.1%}); "
          f"their rel: median {good.rel.median():.3f}, share above 0.2 {(good.rel > 0.2).mean():.1%}", flush=True)
    for f in ["corr_med", "corr_min", "bg_frac", "pred_rank", "share_dev"]:
        g = good[[f, "rel"]].dropna()
        rho = g[f].rank().corr(g.rel.rank())
        q = pd.qcut(g[f].rank(method="first"), 5, labels=False)
        means = g.groupby(q).rel.mean().values
        print(f"{f:10s} spearman {rho:+.3f}  mean rel by quintile {' '.join(f'{m:.3f}' for m in means)}", flush=True)
