"""ion_offset.py <quant_dir> <dia_quant.parquet> <out_dir> [arm ...]: a cross-run model of the
precursor's ions with a constant interference term per ion, from the per-ion areas of the pass-2
tables.

Over the precursor's runs r, ion i's area is modelled as A[r, i] = P[r] * s[i] + b[i]: the
precursor's abundance P, the ion's share s, and a constant b[i] in [0, min over runs of A[r, i]]
for signal of another analyte that the ion carries in every run. A constant added to every run
compresses the precursor's ratios; a clean ion gets b near 0. P, s and b are fitted by alternating
least squares over the study's 8 best co-eluting ions (finalize's set).

The model does not identify b: P + c and b - c s give the same areas for any c, and the fold
change of P depends on c. The start (P at the summed areas, b = 0) picks one solution; only the
differences of b / s between one precursor's ions are identified.

  xcorr8      the summed areas of the 8 ions (finalize; checked against quantity_frag)
  off         the summed areas less sum(b)
  offeb       the summed areas less each ion's intercept on P, shrunk toward 0 by
              tau2 / (tau2 + its sampling variance), tau2 the variance of the relative
              interference over the study's ions (method of moments). Where P barely changes over
              the runs the intercept is not identified, its variance is large and it is not removed.
  offjs       as offeb with tau2 from the precursor's own ions (James-Stein)

An earlier run of this script also had rank1 (P * sum(s) with b = 0), off_half (sum(b) / 2) and
offr1 (P * sum(s) with b); the README gives their numbers.

A precursor needs 3 runs with an area above 0 to be fitted; otherwise every arm keeps xcorr8.
Normalisation and the quick score are those of ion_arms.py; rt_norm.py applies finalize's
normalisation to an arm's table.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_arms as ia  # noqa: E402

ITERATIONS = 30


def fit(A, obs, offset):
    """Alternating least squares for A = P s^T + 1 b^T over the observed cells `obs`."""
    n_runs, n_ions = A.shape
    Z = np.where(obs, A, 0.0)
    P = Z.sum(1)
    P = np.where(P > 0, P, np.nan)
    P = np.where(np.isnan(P), np.nanmedian(P), P)
    s = np.ones(n_ions)
    b = np.zeros(n_ions)
    lo = np.where(obs, A, np.inf).min(0)
    lo = np.where(np.isfinite(lo), np.maximum(lo, 0.0), 0.0)
    for _ in range(ITERATIONS):
        for i in range(n_ions):
            o = obs[:, i]
            if o.sum() < 2:
                s[i], b[i] = 0.0, 0.0
                continue
            p, y = P[o], A[o, i]
            if offset:
                pm, ym = p.mean(), y.mean()
                vp = ((p - pm) ** 2).sum()
                si = ((p - pm) * (y - ym)).sum() / vp if vp > 0 else ym / pm
                bi = min(max(ym - si * pm, 0.0), lo[i])
            else:
                bi = 0.0
            si = max((p * (y - bi)).sum() / (p * p).sum(), 0.0)
            s[i], b[i] = si, bi
        for r in range(n_runs):
            o = obs[r]
            den = (s[o] ** 2).sum()
            if den > 0:
                P[r] = max((s[o] * (A[r, o] - b[o])).sum() / den, 0.0)
    return P, s, b


def intercepts(A, obs, P):
    """Each ion's intercept on P in units of its mean area, the intercept's leverage, the ion's
    mean and minimum area, and the relative residual sum of squares and degrees of freedom
    pooled over the ions."""
    n_ions = A.shape[1]
    rel, lev, scale, lo = np.zeros(n_ions), np.full(n_ions, np.inf), np.ones(n_ions), np.zeros(n_ions)
    ss, dof = 0.0, 0
    for i in range(n_ions):
        o = obs[:, i]
        if o.sum() < 3:
            continue
        p, y = P[o], A[o, i]
        pm, ym = p.mean(), y.mean()
        sxx = ((p - pm) ** 2).sum()
        if sxx <= 0 or ym <= 0:
            continue
        si = ((p - pm) * (y - ym)).sum() / sxx
        bi = ym - si * pm
        ss += float((((y - si * p - bi) / ym) ** 2).sum())
        dof += len(y) - 2
        scale[i], lo[i] = ym, max(y.min(), 0.0)
        rel[i] = bi / ym
        lev[i] = 1.0 / len(y) + pm * pm / sxx
    return rel, lev, scale, lo, ss, dof


def shrunk(rel, var, scale, lo, tau2):
    ok = np.isfinite(var)
    k = np.where(ok, tau2 / (tau2 + np.where(ok, var, 1.0)), 0.0)
    return np.clip(rel * k * scale, 0.0, lo)


def ingredients(a, c):
    n_runs, n_ions = a.shape
    pos = a > 0
    A = np.where(pos, a, 0.0)
    with np.errstate(all="ignore"):
        mc = np.nanmedian(np.where(np.isnan(a), np.nan, c), axis=0)
    mc = np.where(np.isnan(mc), -np.inf, mc)
    x8 = np.argsort(-mc, kind="stable")[:8]
    has = pos[:, x8].any(1)
    base = np.where(has, A[:, x8].sum(1), np.nan)
    if has.sum() < 3:
        return {"base": base}
    sub = A[has][:, x8]
    obs = ~np.isnan(a[has][:, x8])
    P1, s1, b1 = fit(sub, obs, True)
    rel, lev, scale, lo, ss, dof = intercepts(sub, obs, P1)
    var = np.where(np.isfinite(lev), ss / dof * np.where(np.isfinite(lev), lev, 0.0), np.inf) if dof else np.full(len(lev), np.inf)
    return {"base": base, "has": has, "obs": obs, "summed": np.where(obs, sub, 0.0).sum(1), "b1": b1,
            "rel": rel, "var": var, "scale": scale, "lo": lo}


CACHE = []
TAU2 = [0.0]


def collect(a, c, b_unused):
    CACHE.append(ingredients(a, c))
    return {}


def study_tau2():
    """Variance of the relative interference over the study's ions (method of moments with
    weights 1 / (var + tau2)^2, iterated)."""
    rel = np.concatenate([g["rel"] for g in CACHE if "rel" in g])
    var = np.concatenate([g["var"] for g in CACHE if "rel" in g])
    ok = np.isfinite(var) & (var > 0)
    rel, var = rel[ok], var[ok]
    t = float(np.median(rel ** 2))
    for _ in range(50):
        w = 1.0 / (var + t) ** 2
        t = max(float((w * (rel ** 2 - var)).sum() / w.sum()), 0.0)
    print(f"study interference prior: tau2 {t:.4g} over {len(rel)} ions; median sampling variance "
          f"{np.median(var):.4g}", flush=True)
    return t


POS = [0]


def per_precursor(a, c, b_unused):
    g = CACHE[POS[0]]
    POS[0] += 1
    base = g["base"]
    out = {"xcorr8": base}
    if "has" not in g:
        for k in ("off", "offeb", "offjs"):
            out[k] = base
        return out
    has, obs, summed, b1 = g["has"], g["obs"], g["summed"], g["b1"]
    rel, var, scale, lo = g["rel"], g["var"], g["scale"], g["lo"]
    ok = np.isfinite(var)
    js = max(float(np.mean(rel[ok] ** 2) - np.mean(var[ok])), 0.0) if ok.sum() >= 2 else 0.0
    used = (obs & (b1[None, :] > 0)).astype(float)
    arms = {
        "off": summed - (used * b1[None, :]).sum(1),
        "offeb": summed - (obs * shrunk(rel, var, scale, lo, TAU2[0])[None, :]).sum(1),
        "offjs": summed - (obs * shrunk(rel, var, scale, lo, js)[None, :]).sum(1),
    }
    for k, v in arms.items():
        q = base.copy()
        q[has] = np.where(v > 0, v, np.nan)
        out[k] = q
    return out


if __name__ == "__main__":
    ia.NORMS = ("median",)
    ia.per_precursor = collect
    ia.main()
    TAU2[0] = study_tau2()
    ia.per_precursor = per_precursor
    ia.main()
