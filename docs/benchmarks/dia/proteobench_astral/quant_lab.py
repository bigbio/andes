"""quant_lab.py <quant_dir> <dia_quant.parquet> <out_dir>: study quantity arms on the pass-2 tables of
schema 1.5, for precision at low signal.

  base     finalize's quantity: the 8 ions by median co-elution correlation, ions whose median
           pairwise own share is below one half last (exclmaj), each area times its median mixture
           own share over the runs (checked against quantity_frag)
  ivw8     base's ions, weighted. An ion's scaled area a_j (area times its median own share m_j)
           is modelled as s_j P plus noise whose variance is proportional to what the window
           holds: m_j (s_j P + m_j L b_j), shot noise of the signal and the background (b_j the
           ion's background per cycle, L the window's cycles). The least-squares estimate of P
           weights a_j by s_j / (m_j (s_j P + m_j L b_j)); s_j, b_j and P are medians over the
           precursor's runs, so every run takes the same linear combination. The quantity is
           that estimate times sum(s_j), so a precursor without background keeps the plain sum.
           At high signal the weights are equal (the sum); at low signal they follow each ion's
           signal over its background.
  ivw12    ivw8 over every ion whose median pairwise own share is at least one half
  ivwall   ivw8 over every ion with a correlation
  adapt12  ivw12 for a precursor whose 8 ions hold less signal than background in the window
           (median over its runs of their scaled area sum below the window's cycles times the
           sum of their scaled median backgrounds per cycle), base otherwise
  adaptall the same with ivwall
  cmp8     base's ions with an area above background in every reported run of the precursor
           (base when none)
  cmp12    every such ion whose median pairwise own share is at least one half (base when none)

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

N_SEL = 8
WINDOW_CYCLES = 5
ARMS = ["base", "ivw8", "ivw12", "ivwall", "adapt12", "adaptall", "cmp8", "cmp12"]


def load(qdir, stem, rows):
    m = ish.load(qdir, stem, rows)
    flags, partners = ish.shared_flags(m)
    m["shared"] = flags
    m["own"] = ish.own_shares(m, partners)
    t = pq.read_table(ia.pass2_path(qdir, stem), columns=["peptide", "charge", "decoy", "xfer", "quant_ion_own"]).to_pandas()
    t = t[~t.decoy]
    t["xfer_o"] = (t.xfer > 0.5).astype(int)
    t = t.drop_duplicates(["peptide", "charge", "xfer_o"])[["peptide", "charge", "xfer_o", "quant_ion_own"]]
    m = m.merge(t, left_on=["peptide", "charge", "xfer_i"], right_on=["peptide", "charge", "xfer_o"], how="left")
    n = m.quant_ion_area.map(len)
    m["mix"] = [np.asarray(v, float) if v is not None and len(v) == k else np.ones(k)
                for v, k in zip(m.quant_ion_own, n)]
    return m


def ranked(mc, last):
    return np.asarray(sorted(np.flatnonzero(np.isfinite(mc)), key=lambda j: (last[j], -mc[j]))[:N_SEL], int)


def weights(Ap, Bp, ms, ions):
    """Per-ion weights over `ions` (zeros elsewhere), scaled so that sum(w * s) = sum(s)."""
    w = np.zeros(Ap.shape[1])
    if len(ions) == 0:
        return w
    a = np.where(np.isfinite(Ap[:, ions]), np.maximum(Ap[:, ions], 0.0), np.nan) * ms[ions]
    tot = np.nansum(a, axis=1)
    ok = tot > 0
    if not ok.any():
        return w
    s = np.nanmedian(a[ok] / tot[ok, None], axis=0)
    s = np.where(np.isfinite(s), s, 0.0)
    P = np.median(tot[ok])
    b = np.nanmedian(Bp[:, ions], axis=0)
    b = np.where(np.isfinite(b), np.maximum(b, 0.0), 0.0)
    m = np.maximum(ms[ions], 1e-6)
    den = m * (s * P + m * WINDOW_CYCLES * b)
    with np.errstate(all="ignore"):
        wi = np.where(den > 0, s / den, 0.0)
    norm = (wi * s).sum()
    if norm <= 0:
        return w
    w[ions] = wi * s.sum() / norm
    return w


def plans(per_run, runs):
    """Per precursor (peptide, charge): finalize's ion choice and mixture scales, and each arm's
    weights, from the reported rows `per_run`."""
    keyed = {stem: {(p, z): i for i, (p, z) in enumerate(zip(m.peptide, m.charge))} for stem, m in per_run.items()}
    plan = {}
    for key in sorted(set().union(*[set(k) for k in keyed.values()])):
        A, B, C, O, M = [], [], [], [], []
        for stem in runs:
            i = keyed[stem].get(key)
            if i is None:
                continue
            m = per_run[stem]
            a = np.asarray(m.quant_ion_area[i], float)
            if len(a) == 0:
                continue
            A.append(a); B.append(np.asarray(m.quant_ion_background[i], float))
            C.append(np.asarray(m.quant_ion_corr[i], float))
            ow = m.own[i]
            O.append(ow if len(ow) == len(a) else np.ones(len(a)))
            M.append(m.mix[i])
        if not A:
            continue
        n = max(len(a) for a in A)
        pad = lambda v, f: np.array([np.r_[x, np.full(n - len(x), f)] for x in v])
        Ap, Bp, Cp = pad(A, np.nan), pad(B, np.nan), pad(C, np.nan)
        with np.errstate(all="ignore"):
            mc = np.nanmedian(np.where(np.isnan(Ap), np.nan, Cp), axis=0)
            Op = pad(O, np.nan)
            Op = np.where(np.isnan(Ap), np.nan, np.where(np.isnan(Op), 0.0, Op))
            maj = ~(np.nanmedian(Op, axis=0) >= 0.5)
            Mp = pad(M, np.nan)
            Mp = np.where(np.isnan(Ap), np.nan, np.where(np.isfinite(Mp), Mp, 1.0))
            ms = np.nanmedian(Mp, axis=0)
        ms = np.where(np.isfinite(ms), np.clip(ms, 0.0, 1.0), 1.0)
        mc = np.where(np.isnan(mc), -np.inf, mc)
        sel = ranked(mc, maj)
        fin = np.flatnonzero(np.isfinite(mc))
        ind = np.zeros(n)
        ind[sel] = 1.0
        with np.errstate(all="ignore"):
            p8 = np.nanmedian(np.nansum(np.where(np.isfinite(Ap[:, sel]), np.maximum(Ap[:, sel], 0.0), 0.0) * ms[sel], axis=1))
            b8 = WINDOW_CYCLES * np.nansum(ms[sel] * np.nan_to_num(np.nanmedian(Bp[:, sel], axis=0)))
        low = bool(p8 < b8)
        w12, wall = weights(Ap, Bp, ms, fin[~maj[fin]]), weights(Ap, Bp, ms, fin)
        full = np.all(np.isfinite(Ap) & (Ap > 0), axis=0)
        c8 = np.zeros(n)
        c8[sel[full[sel]]] = 1.0
        call = np.zeros(n)
        call[fin[~maj[fin] & full[fin]]] = 1.0
        plan[key] = {
            "sel": sel, "ms": ms, "low": low,
            "ivw8": weights(Ap, Bp, ms, sel),
            "ivw12": w12,
            "ivwall": wall,
            "adapt12": w12 if low else ind,
            "adaptall": wall if low else ind,
            "cmp8": c8 if c8.any() else ind,
            "cmp12": call if call.any() else ind,
        }
    print(f"precursors whose 8 ions hold less signal than background in the window: "
          f"{sum(p['low'] for p in plan.values())} of {len(plan)}", flush=True)
    return plan


def base_quantity(p, a):
    """Finalize's quantity of a row with ion areas `a` under plan `p`; NaN without one."""
    a = np.asarray(a, float)
    pos = np.where(np.isfinite(a) & (a > 0), a, 0.0)
    sel = p["sel"][p["sel"] < len(a)]
    v = (pos * p["ms"][:len(a)])[sel].sum()
    return v if v > 0 else np.nan


def main():
    qdir, src, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    per_run = {stem: load(qdir, stem, rep[rep.filename == stem]) for stem in runs}
    plan = plans(per_run, runs)
    vals = {a: [] for a in ARMS}
    for stem in runs:
        m = per_run[stem]
        for i, key in enumerate(zip(m.peptide, m.charge)):
            a = np.asarray(m.quant_ion_area[i], float)
            row = (stem, key[0], key[1])
            if key not in plan or len(a) == 0:
                for arm in ARMS:
                    vals[arm].append(row + (np.nan,))
                continue
            p = plan[key]
            pos = np.where(np.isfinite(a) & (a > 0), a, 0.0)
            scaled = pos * p["ms"][:len(a)]
            vals["base"].append(row + (base_quantity(p, a),))
            for arm in ARMS[1:]:
                w = p[arm][:len(a)]
                v = (w * scaled).sum()
                vals[arm].append(row + (v if (w > 0).any() and v > 0 else np.nan,))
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
        print(f"{arm:8s} n {n:6d}  median|eps| {med:.4f}  H {by['HUMAN']:.4f}  Y {by['YEAST']:.4f}  "
              f"E {by['ECOLI']:.4f}  CV {cv:.4f}  log2 H/Y/E {by['lH']:.3f}/{by['lY']:.3f}/{by['lE']:.3f}", flush=True)
        pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{arm}.dia_quant.parquet"))


if __name__ == "__main__":
    main()
