"""ms1_weight.py <dia_quant.parquet>...: fragment x MS1 weight that minimises the error on the fragment's scale.

Deviations from each precursor's mean over runs hold signal and noise. Noise comes from replicate
groups (runs split in two groups of equal size that maximise within-group correlation, no labels).
Signal = total - noise. MS1's compression relative to the fragment, r = S_FM / S_FF, adds the bias
w^2 (r-1)^2 S_FF to the noise of the mix, so w = (vF - c) / (vF + vM - 2c + (r-1)^2 S_FF).
MS1 signal variance not explained by the fragment's, vE = S_MM - S_FM^2 / S_FF, is error that
repeats within a group (interference that differs between conditions); the last weight adds it.
"""
import sys, itertools, numpy as np, pandas as pd, pyarrow.parquet as pq

for src in sys.argv[1:]:
    e = pq.read_table(src, columns=["filename", "peptide", "charge", "quantity", "quantity_ms1"]).to_pandas()
    e = e[(e.quantity > 0) & (e.quantity_ms1 > 0)]
    k = e.peptide + "/" + e.charge.astype(str)
    F = np.log2(e.assign(k=k).pivot_table(index="k", columns="filename", values="quantity", aggfunc="first"))
    M = np.log2(e.assign(k=k).pivot_table(index="k", columns="filename", values="quantity_ms1", aggfunc="first"))
    idx = F.dropna().index.intersection(M.dropna().index)
    F, M = F.loc[idx], M.loc[idx]
    F = F - F.median(axis=0)
    M = M - M.median(axis=0)
    runs = list(F.columns)
    n = len(runs)
    dF = F.sub(F.mean(axis=1), axis=0)
    dM = M.sub(M.mean(axis=1), axis=0)
    C = np.corrcoef(dF.values.T)
    best = None
    for g in itertools.combinations(range(n), n // 2):
        if 0 not in g:
            continue
        h = [i for i in range(n) if i not in g]
        s = np.mean([C[i, j] for a in (g, h) for i in a for j in a if i < j])
        if best is None or s > best[0]:
            best = (s, list(g), h)
    groups = [best[1], best[2]]
    print(src.split("/")[-1], "groups:", [[runs[i][-12:] for i in g] for g in groups])

    def cov(a, b):
        return float(np.mean(a * b))

    nf, nm, nc = [], [], []
    for g in groups:
        cols = [runs[i] for i in g]
        f = F[cols].sub(F[cols].mean(axis=1), axis=0).values.ravel()
        m = M[cols].sub(M[cols].mean(axis=1), axis=0).values.ravel()
        nf.append(cov(f, f)); nm.append(cov(m, m)); nc.append(cov(f, m))
    gsz = n // 2
    s2F, s2M, s2c = [np.mean(x) * gsz / (gsz - 1) for x in (nf, nm, nc)]
    a, b = dF.values.ravel(), dM.values.ravel()
    tF, tM, tc = cov(a, a), cov(b, b), cov(a, b)
    q = (n - 1) / n
    SFF, SMM, SFM = tF - q * s2F, tM - q * s2M, tc - q * s2c
    r = SFM / SFF
    print(f"  precursors {len(idx)}  noise vF {s2F:.4f} vM {s2M:.4f} c {s2c:.4f}  signal SFF {SFF:.4f} SMM {SMM:.4f} SFM {SFM:.4f}")
    print(f"  r = SFM/SFF {r:.3f}   sqrt(SMM/SFF) {np.sqrt(max(SMM, 0) / SFF):.3f}")
    wv = (s2F - s2c) / (s2F + s2M - 2 * s2c)
    wm = (s2F - s2c) / (s2F + s2M - 2 * s2c + (r - 1) ** 2 * SFF)
    print(f"  w noise-only {wv:.3f}   w with compression {wm:.3f}")
    vE = SMM - SFM ** 2 / SFF
    ws = q * (s2F - s2c) / (q * (s2F + s2M - 2 * s2c) + (r - 1) ** 2 * SFF + vE)
    print(f"  MS1 between-group error not shared with the fragment {vE:.4f}   w with it {ws:.3f}")
