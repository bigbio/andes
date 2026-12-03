"""ion_share.py <quant_dir> <dia_quant.parquet> <out_dir>: quantity arms that handle fragment ions
shared with another reported precursor of the same run (a lite joint deconvolution).

Reads each ion's m/z and predicted intensity and each row's quantity-window place from the pass-2
table (schema 1.4: quant_ion_mz, quant_ion_pred, quant_window, quant_rt_lo, quant_rt_hi). For an
older table it needs the experimental ion sidecar of branch exp/ion-share
(<quant_dir>/dia_pass2/xfer/<stem>.ions.tsv: each kept target row's isolation range,
quantity-window RT range, and its ions' m/z and predicted intensity, in the order of the per-ion
quantity columns).

In a run, ion i of a reported precursor p is shared when another reported precursor q of the
same isolation window, whose quantity window overlaps p's in RT, has an ion within twice the
extraction tolerance of i's m/z (the two extraction windows overlap): the trace of i then holds
q's signal too. The study's ion choice of finalize takes the 8 ions with the highest median
co-elution correlation (xcorr8).

  xcorr8      finalize (checked against quantity_frag)
  excl        the 8 ions by correlation, ions never shared in the precursor's runs first
  exclall     only ions never shared (up to 8 by correlation); none left: missing
  alloc       xcorr8, each shared ion's area in a run split by expected contributions: p's own,
              from its unshared ions of the 8 and its predicted intensities, against each q's,
              from q's unshared ions and predicted intensities, times the RT overlap fraction
  exclmaj     the 8 ions by correlation, ions last whose median own share over the precursor's
              runs is below one half (mostly another precursor's signal); own share as in alloc,
              p's scale from all its unshared ions, 1 for an unshared ion, an ion without an
              estimate counted as shared
  exclmaj_alloc  exclmaj, then each shared ion's area times its own share in that run
  jexcl       exclmaj with own shares from a joint fit (joint_shares: non-negative scales of all
              precursors of a group of rows that share ions, fitted to every ion's area)
  jnnls       exclmaj, then each shared ion's area times its joint own share
  jnnls_x8    xcorr8, then each shared ion's area times its joint own share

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

FRAG_TRACE_PPM = 7.0
TOL = 2 * FRAG_TRACE_PPM * 1e-6
N_SEL = 8


def sidecar_path(qdir, stem):
    x = os.path.join(qdir, "dia_pass2", "xfer", stem + ".ions.tsv")
    return x if os.path.exists(x) else os.path.join(qdir, "dia_pass2", stem + ".ions.tsv")


PLACE = ["quant_ion_mz", "quant_ion_pred", "quant_window", "quant_rt_lo", "quant_rt_hi"]


def table_identity(qdir, stem):
    """The schema-1.4 identity and place columns of a run's target rows, or None."""
    path = ia.pass2_path(qdir, stem)
    names = pq.read_schema(path).names
    if "quant_ion_mz" not in names:
        return None
    cols = ["peptide", "charge", "decoy"] + PLACE + (["xfer"] if "xfer" in names else [])
    t = pq.read_table(path, columns=cols).to_pandas()
    t = t[~t.decoy]
    t["xfer"] = (t.xfer > 0.5).astype(int) if "xfer" in t else 0
    as_arr = lambda v: np.asarray(v, float) if v is not None else np.zeros(0)
    return pd.DataFrame({"peptide": t.peptide, "charge": t.charge, "xfer": t.xfer,
                         "iso_lo": t.quant_window.astype(float), "iso_hi": t.quant_window.astype(float),
                         "rt_lo": t.quant_rt_lo, "rt_hi": t.quant_rt_hi,
                         "ion_mz": t.quant_ion_mz.map(as_arr), "ion_pred": t.quant_ion_pred.map(as_arr)})


def load(qdir, stem, rows):
    m = ia.load_run(qdir, stem, rows).reset_index(drop=True)
    sc = table_identity(qdir, stem)
    if sc is None:
        sc = pd.read_csv(sidecar_path(qdir, stem), sep="\t")
        for c in ("ion_mz", "ion_pred"):
            sc[c] = sc[c].map(lambda s: np.array(s.split(","), float) if isinstance(s, str) else np.zeros(0))
    xf = (m["xfer"] > 0.5).astype(int) if "xfer" in m else 0
    m["xfer_i"] = xf
    sc = sc.drop_duplicates(["peptide", "charge", "xfer"])
    m = m.merge(sc, left_on=["peptide", "charge", "xfer_i"], right_on=["peptide", "charge", "xfer"],
                how="left", suffixes=("", "_sc"))
    missing = m.ion_mz.isna()
    empty = lambda: pd.Series([np.zeros(0)] * len(m), index=m.index, dtype=object)
    m["mz"] = m.ion_mz.where(~missing, empty())
    m["pred"] = m.ion_pred.where(~missing, empty())
    n_area = m.quant_ion_area.map(len)
    bad = (m.mz.map(len) != n_area) & (n_area > 0)
    print(f"{stem}: {len(m)} rows, {int(missing.sum())} without ion identities, {int(bad.sum())} ion-count "
          f"mismatches", flush=True)
    m.loc[bad, "mz"] = pd.Series([np.zeros(0)] * int(bad.sum()), index=m.index[bad], dtype=object)
    return m


def shared_flags(m):
    """Per row: boolean array over its ions (shared in this run), and per shared ion the list of
    (other row, other ion, RT overlap fraction of the other row's window)."""
    rows, ions, mz, win, lo, hi = [], [], [], [], [], []
    for r, (z, a, b, l, h) in enumerate(zip(m.mz, m.iso_lo, m.iso_hi, m.rt_lo, m.rt_hi)):
        if len(z) == 0 or not np.isfinite(l):
            continue
        rows.extend([r] * len(z)); ions.extend(range(len(z))); mz.extend(z)
        win.extend([round(a, 3)] * len(z)); lo.extend([l] * len(z)); hi.extend([h] * len(z))
    rows, ions, mz, win, lo, hi = map(np.asarray, (rows, ions, mz, win, lo, hi))
    order = np.lexsort((mz, win))
    rows, ions, mz, win, lo, hi = (v[order] for v in (rows, ions, mz, win, lo, hi))
    flags = [np.zeros(len(z), bool) for z in m.mz]
    partners = {}
    d = 1
    while d < len(mz):
        close = (win[d:] == win[:-d]) & (mz[d:] - mz[:-d] <= TOL * mz[:-d])
        if not close.any():
            break
        i = np.flatnonzero(close)
        j = i + d
        ov = (np.minimum(hi[i], hi[j]) - np.maximum(lo[i], lo[j]))
        hit = (ov > 0) & (rows[i] != rows[j])
        for a, b, o in zip(i[hit], j[hit], ov[hit]):
            ra, rb = rows[a], rows[b]
            flags[ra][ions[a]] = True
            flags[rb][ions[b]] = True
            wa, wb = max(hi[a] - lo[a], 1e-9), max(hi[b] - lo[b], 1e-9)
            partners.setdefault((ra, ions[a]), []).append((rb, ions[b], o / wb))
            partners.setdefault((rb, ions[b]), []).append((ra, ions[a], o / wa))
        d += 1
    return flags, partners


def own_shares(m, partners):
    """Per row: own share of every ion in this run (1 unshared, NaN without an estimate)."""
    scale = []
    for a, p, sh in zip(m.quant_ion_area, m.pred, m.shared):
        a = np.asarray(a, float)
        if len(p) != len(a) or len(sh) != len(a):
            scale.append(np.nan)
            continue
        c = (~sh) & (a > 0)
        scale.append(a[c].sum() / p[c].sum() if c.any() and p[c].sum() > 0 else np.nan)
    out = []
    for i, (a, p, sh) in enumerate(zip(m.quant_ion_area, m.pred, m.shared)):
        o = np.ones(len(a))
        if len(p) != len(a) or len(sh) != len(a):
            out.append(o)
            continue
        for j in np.flatnonzero(sh):
            e_p = scale[i] * p[j]
            e_q = sum(scale[r2] * m.pred[r2][j2] * ovf for (r2, j2, ovf) in partners.get((i, j), [])
                      if np.isfinite(scale[r2]))
            o[j] = e_p / (e_p + e_q) if np.isfinite(e_p) and e_p + e_q > 0 else np.nan
        out.append(o)
    return out


def joint_shares(m, partners, max_rows=400):
    """Own share of every ion from a joint fit: per connected group of rows that share ions, the
    non-negative scales x minimising the relative residual of every ion's area against
    x_p pred_p + sum over partners x_q pred_q overlap (scipy nnls). Groups above `max_rows` keep
    the own_shares estimate."""
    from scipy.optimize import nnls
    n = len(m)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (r, _), lst in partners.items():
        for (r2, _, _) in lst:
            a, b = find(r), find(r2)
            if a != b:
                parent[a] = b
    comps = {}
    for r in sorted({r for (r, _) in partners}):
        comps.setdefault(find(r), []).append(r)
    out = [np.array(o, float) for o in m.own]
    areas = [np.asarray(a, float) for a in m.quant_ion_area]
    sizes, big = [], 0
    for comp in comps.values():
        sizes.append(len(comp))
        if len(comp) > max_rows:
            big += 1
            continue
        k = {r: c for c, r in enumerate(comp)}
        ok = [r for r in comp if len(m.pred[r]) == len(areas[r]) and len(m.shared[r]) == len(areas[r])]
        scale0 = {}
        for r in ok:
            pos, p, sh = np.maximum(areas[r], 0), m.pred[r], m.shared[r]
            c = ~sh & (pos > 0)
            s = pos[c].sum() / p[c].sum() if c.any() and p[c].sum() > 0 else np.nan
            if not np.isfinite(s):
                s = pos.sum() / p.sum() if p.sum() > 0 else np.nan
            scale0[r] = s
        X, y, w = [], [], []
        for r in ok:
            pos, p = np.maximum(areas[r], 0), m.pred[r]
            for j in range(len(p)):
                if not (np.isfinite(p[j]) and p[j] > 0 and np.isfinite(scale0[r]) and scale0[r] > 0):
                    continue
                row = np.zeros(len(comp))
                row[k[r]] = p[j]
                for (r2, j2, ovf) in partners.get((r, j), []):
                    if r2 in k and len(m.pred[r2]) > j2:
                        row[k[r2]] += m.pred[r2][j2] * ovf
                X.append(row); y.append(pos[j]); w.append(1.0 / (scale0[r] * p[j]))
        if not X:
            continue
        X, y, w = np.array(X), np.array(y), np.array(w)
        x, _ = nnls(X * w[:, None], y * w)
        for r in ok:
            p = m.pred[r]
            for j in np.flatnonzero(m.shared[r]):
                mine = x[k[r]] * p[j]
                theirs = sum(x[k[r2]] * m.pred[r2][j2] * ovf for (r2, j2, ovf) in partners.get((r, j), [])
                             if r2 in k and len(m.pred[r2]) > j2)
                out[r][j] = mine / (mine + theirs) if mine + theirs > 0 else np.nan
    if sizes:
        print(f"joint: {len(sizes)} groups, rows per group median {int(np.median(sizes))}, max {max(sizes)}, "
              f"{big} above {max_rows} kept the own_shares estimate", flush=True)
    return out


def main():
    qdir, src, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    rep["species"] = rep.proteins.map(ia.species)
    per_run = {}
    for stem in runs:
        m = load(qdir, stem, rep[rep.filename == stem])
        flags, partners = shared_flags(m)
        m["shared"] = flags
        n_ions = sum(len(f) for f in flags)
        n_sh = sum(int(f.sum()) for f in flags)
        print(f"{stem}: {n_sh} of {n_ions} ions shared ({n_sh / max(n_ions, 1):.1%})", flush=True)
        m["own"] = own_shares(m, partners)
        m["jown"] = joint_shares(m, partners)
        per_run[stem] = (m, partners)
    keyed = {stem: {(p, z): i for i, (p, z) in enumerate(zip(m.peptide, m.charge))} for stem, (m, _) in per_run.items()}
    allkeys = sorted(set().union(*[set(k) for k in keyed.values()]))
    sel_of, unsh_of = {}, {}
    for key in allkeys:
        areas, corrs, shared, owns, jowns = [], [], [], [], []
        for stem in runs:
            i = keyed[stem].get(key)
            if i is None:
                continue
            m = per_run[stem][0]
            a = np.asarray(m.quant_ion_area[i], float)
            if len(a) == 0:
                continue
            areas.append(a); corrs.append(np.asarray(m.quant_ion_corr[i], float))
            ow = m.own[i]
            owns.append(ow if len(ow) == len(a) else np.ones(len(a)))
            jw = m.jown[i]
            jowns.append(jw if len(jw) == len(a) else np.ones(len(a)))
            sh = m.shared[i]
            shared.append(sh if len(sh) == len(a) else np.zeros(len(a), bool))
        if not areas:
            continue
        n = max(len(a) for a in areas)
        pad = lambda v, f: np.array([np.r_[x, np.full(n - len(x), f)] for x in v])
        A, C, S = pad(areas, np.nan), pad(corrs, np.nan), pad(shared, False)
        with np.errstate(all="ignore"):
            mc = np.nanmedian(np.where(np.isnan(A), np.nan, C), axis=0)
        mc = np.where(np.isnan(mc), -np.inf, mc)
        ever = S.any(0)
        x8 = np.argsort(-mc, kind="stable")[:N_SEL]
        x8 = x8[np.isfinite(mc[x8])]
        excl = sorted(np.flatnonzero(np.isfinite(mc)), key=lambda j: (ever[j], -mc[j]))[:N_SEL]
        exclall = [j for j in np.argsort(-mc, kind="stable") if np.isfinite(mc[j]) and not ever[j]][:N_SEL]
        O = pad(owns, np.nan)
        O = np.where(np.isnan(A), np.nan, np.where(np.isnan(O) & ~np.isnan(A), 0.0, O))
        with np.errstate(all="ignore"):
            mo = np.nanmedian(O, axis=0)
        maj = ~(mo >= 0.5)
        exclmaj = sorted(np.flatnonzero(np.isfinite(mc)), key=lambda j: (maj[j], -mc[j]))[:N_SEL]
        J = pad(jowns, np.nan)
        J = np.where(np.isnan(A), np.nan, np.where(np.isnan(J) & ~np.isnan(A), 0.0, J))
        with np.errstate(all="ignore"):
            jmaj = ~(np.nanmedian(J, axis=0) >= 0.5)
        jexcl = sorted(np.flatnonzero(np.isfinite(mc)), key=lambda j: (jmaj[j], -mc[j]))[:N_SEL]
        sel_of[key] = {"xcorr8": x8, "excl": np.asarray(excl, int), "exclall": np.asarray(exclall, int),
                       "exclmaj": np.asarray(exclmaj, int), "jexcl": np.asarray(jexcl, int)}
        unsh_of[key] = ~ever
    arms = {a: [] for a in ("xcorr8", "excl", "exclall", "alloc", "exclmaj", "exclmaj_alloc", "jexcl", "jnnls", "jnnls_x8")}
    n_alloc, frac = 0, []
    for stem in runs:
        m, partners = per_run[stem]
        for i, key in enumerate(zip(m.peptide, m.charge)):
            a = np.asarray(m.quant_ion_area[i], float)
            if key not in sel_of or len(a) == 0:
                for arm in arms:
                    arms[arm].append((stem, key[0], key[1], np.nan))
                continue
            pos = np.where(a > 0, a, 0.0)
            for arm in ("xcorr8", "excl", "exclall", "exclmaj", "jexcl"):
                s = sel_of[key][arm]
                s = s[s < len(a)]
                v = pos[s].sum() if len(s) and (a[s] > 0).any() else np.nan
                arms[arm].append((stem, key[0], key[1], v))
            s = sel_of[key]["exclmaj"]
            s = s[s < len(a)]
            ow = m.own[i] if len(m.own[i]) == len(a) else np.ones(len(a))
            ow = np.where(np.isnan(ow), 1.0, ow)
            v = (pos[s] * ow[s]).sum() if len(s) and (a[s] > 0).any() else np.nan
            arms["exclmaj_alloc"].append((stem, key[0], key[1], v))
            jw = m.jown[i] if len(m.jown[i]) == len(a) else np.ones(len(a))
            jw = np.where(np.isnan(jw), 1.0, jw)
            for arm, sel in (("jnnls", "exclmaj"), ("jnnls_x8", "xcorr8")):
                s = sel_of[key][sel]
                s = s[s < len(a)]
                v = (pos[s] * jw[s]).sum() if len(s) and (a[s] > 0).any() else np.nan
                arms[arm].append((stem, key[0], key[1], v))
            s = sel_of[key]["xcorr8"]
            s = s[s < len(a)]
            alloc = pos.copy()
            pred = m.pred[i]
            sh = m.shared[i]
            if len(pred) == len(a) and len(sh) == len(a):
                own_clean = [j for j in s if not sh[j]]
                if own_clean and pos[own_clean].sum() > 0 and pred[own_clean].sum() > 0:
                    scale_p = pos[own_clean].sum() / pred[own_clean].sum()
                    for j in s:
                        if not sh[j] or pos[j] <= 0:
                            continue
                        e_p = scale_p * pred[j]
                        e_q = 0.0
                        for (r2, j2, ovf) in partners.get((i, j), []):
                            a2 = np.asarray(m.quant_ion_area[r2], float)
                            p2 = m.pred[r2]
                            s2 = m.shared[r2]
                            if len(p2) != len(a2) or len(s2) != len(a2):
                                continue
                            clean2 = [k for k in range(len(a2)) if not s2[k] and a2[k] > 0]
                            if clean2 and p2[clean2].sum() > 0:
                                e_q += a2[clean2].sum() / p2[clean2].sum() * p2[j2] * ovf
                        if e_p + e_q > 0:
                            alloc[j] = pos[j] * e_p / (e_p + e_q)
                            n_alloc += 1
                            frac.append(e_p / (e_p + e_q))
            v = alloc[s].sum() if len(s) and (a[s] > 0).any() else np.nan
            arms["alloc"].append((stem, key[0], key[1], v))
    if frac:
        print(f"alloc: {n_alloc} shared ion areas split; own share median {np.median(frac):.3f}, "
              f"quartiles {np.quantile(frac, 0.25):.3f} / {np.quantile(frac, 0.75):.3f}", flush=True)
    n_keys = len(sel_of)
    ever_any = sum(1 for k in sel_of if (~unsh_of[k][sel_of[k]['xcorr8']]).any())
    print(f"precursors {n_keys}; with a shared ion among the 8: {ever_any} ({ever_any / max(n_keys, 1):.1%})", flush=True)
    keep = [c for c in rep.columns if c != "species"]
    for arm, vals in arms.items():
        q = pd.DataFrame(vals, columns=["filename", "peptide", "charge", "q"])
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
