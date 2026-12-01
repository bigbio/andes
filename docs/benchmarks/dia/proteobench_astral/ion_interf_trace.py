"""ion_interf_trace.py <trace_quant_dir> <dia_quant.parquet>: do per-run trace features of an ion predict
the offset that the cross-run fit of ion_offset.py assigns to it? That offset is not identified
(see ion_interf_diag.py); it is a relative offset under the fit's convention.

Reads the per-ion traces of the experimental pass-2 tables (ion_traces.py; apex +- 8 cycles). The
study's 8 best co-eluting ions give per-run areas (trace less background, floored at 0, apex +- 2),
and ion_offset.py's fit P[r] s[i] + b[i] gives each ion's relative interference rel = b / mean
area and its sampling variance. Only ions whose rel is well determined (sampling variance below
the study prior tau2) are scored. Features, each the median over the precursor's runs of a value
computed inside one run against the other 7 ions (u: their summed trace):

  excess      1 - sum min(y, alpha u) / sum y over apex +- 4, alpha the median of y / u over
              apex +- 1: the ion's signal above the shared elution profile
  flank       log2 of the ion's (apex +- 3..8) / (apex +- 2) signal less the same for u
  resid       1 - Pearson correlation of y and u over apex +- 4
  corr_med    the stored co-elution correlation (for comparison with ion_interf_diag.py)

For each feature: Spearman correlation with rel and the mean rel per feature quintile.
A diagnostic only: no model is fitted, and these studies are benchmarks, not training data.
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_offset as io  # noqa: E402
import ion_traces as it  # noqa: E402

N_SEL = 8


def features(y, k):
    """Per-run features of ion k against the other ions (y: runs x ions x cycles, floored)."""
    others = np.delete(y, k, axis=1).sum(1)
    yk = y[:, k, :]
    core, wide = it.window(1), it.window(4)
    inner = it.window(2)
    exc, fl, rs = [], [], []
    for r in range(y.shape[0]):
        u, v = others[r], yk[r]
        if not (np.nansum(v[wide]) > 0 and np.nansum(u[wide]) > 0):
            continue
        with np.errstate(all="ignore"):
            ratio = v[core] / u[core]
        ratio = ratio[np.isfinite(ratio)]
        if len(ratio) == 0:
            continue
        alpha = np.median(ratio)
        exc.append(1.0 - np.nansum(np.minimum(v[wide], alpha * u[wide])) / np.nansum(v[wide]))
        out_v = np.nansum(v) - np.nansum(v[inner])
        out_u = np.nansum(u) - np.nansum(u[inner])
        ev, eu = 1e-3 * np.nansum(v[inner]) + 1e-12, 1e-3 * np.nansum(u[inner]) + 1e-12
        fl.append(np.log2((out_v + ev) / (np.nansum(v[inner]) + ev)) - np.log2((out_u + eu) / (np.nansum(u[inner]) + eu)))
        a, b = v[wide], u[wide]
        ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() >= 3 and np.std(a[ok]) > 0 and np.std(b[ok]) > 0:
            rs.append(1.0 - np.corrcoef(a[ok], b[ok])[0, 1])
    med = lambda x: float(np.median(x)) if x else np.nan
    return med(exc), med(fl), med(rs)


def main():
    qdir, src = sys.argv[1:3]
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    keys, A, B, C, T = [], [], [], [], []
    for stem in runs:
        k, a, b, c, tr = it.load_run(qdir, stem, rep[rep.filename == stem])
        print(f"{stem}: {len(k)} joined", flush=True)
        keys.append(k); A.append(a); B.append(b); C.append(c); T.append(tr)
    keys = pd.concat(keys, ignore_index=True)
    A, B, C, T = (np.concatenate(v) for v in (A, B, C, T))
    rows = []
    for _, ix in keys.groupby(["peptide", "charge"], sort=False).indices.items():
        if len(ix) < 3:
            continue
        a, b, c, tr = A[ix], B[ix], C[ix], T[ix]
        with np.errstate(all="ignore"):
            mc = np.nanmedian(np.where(np.isnan(a), np.nan, c), axis=0)
        mc = np.where(np.isnan(mc), -np.inf, mc)
        sel = np.argsort(-mc, kind="stable")[:N_SEL]
        sel = sel[np.isfinite(mc[sel])]
        if len(sel) < 3:
            continue
        y = tr[:, sel, :] - np.nan_to_num(b[:, sel])[:, :, None]
        y = np.where(np.isnan(y), np.nan, np.maximum(y, 0.0))
        area = np.nan_to_num(y[:, :, it.window(it.HALF)]).sum(2)
        has = (area > 0).any(1)
        if has.sum() < 3:
            continue
        sub, yy = area[has], y[has]
        obs = np.ones_like(sub, bool)
        P, s, _ = io.fit(sub, obs, True)
        rel, lev, scale, lo, ss, dof = io.intercepts(sub, obs, P)
        if not dof:
            continue
        var = np.where(np.isfinite(lev), ss / dof * np.where(np.isfinite(lev), lev, 0.0), np.inf)
        for k in range(len(sel)):
            if not np.isfinite(var[k]):
                continue
            e, f, r = features(yy, k)
            rows.append((rel[k], var[k], e, f, r, float(mc[sel[k]])))
    d = pd.DataFrame(rows, columns=["rel", "var", "excess", "flank", "resid", "corr_med"])
    rel, var = d.rel.values, d["var"].values
    t = float(np.median(rel ** 2))
    for _ in range(50):
        w = 1.0 / (var + t) ** 2
        t = max(float((w * (rel ** 2 - var)).sum() / w.sum()), 0.0)
    good = d[d["var"] < t]
    print(f"ions {len(d)}, tau2 {t:.4g}, well determined {len(good)} ({len(good) / len(d):.1%}); "
          f"their rel: median {good.rel.median():.3f}", flush=True)
    for f in ["excess", "flank", "resid", "corr_med"]:
        g = good[[f, "rel"]].dropna()
        rho = g[f].rank().corr(g.rel.rank())
        q = pd.qcut(g[f].rank(method="first"), 5, labels=False)
        means = g.groupby(q).rel.mean().values
        print(f"{f:10s} spearman {rho:+.3f}  mean rel by quintile {' '.join(f'{m:.3f}' for m in means)}", flush=True)
    both = good[["excess", "flank", "resid", "corr_med", "rel"]].dropna()
    print("feature rank correlations:\n" + both.rank().corr().round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
