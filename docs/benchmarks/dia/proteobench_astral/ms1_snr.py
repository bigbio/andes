"""ms1_snr.py <dia_quant.parquet>...: between-group / within-group variance of fragment^(1-w) x MS1^w.

Groups are the two equal run groups with the highest within-group correlation (no labels).
CV-style criteria reward a quantity that shrinks toward the precursor mean. This ratio does not:
shrinking the between-group differences lowers it as much as noise raises the denominator.
"""
import sys, itertools, numpy as np, pyarrow.parquet as pq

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
    n = F.shape[1]
    C = np.corrcoef(F.sub(F.mean(axis=1), axis=0).values.T)
    best = None
    for g in itertools.combinations(range(n), n // 2):
        if 0 not in g:
            continue
        h = [i for i in range(n) if i not in g]
        s = np.mean([C[i, j] for a in (g, h) for i in a for j in a if i < j])
        if best is None or s > best[0]:
            best = (s, list(g), h)
    g, h = best[1], best[2]
    print(src.split("/")[-1], "precursors", len(idx))
    for w in np.arange(0, 0.55, 0.05):
        X = ((1 - w) * F + w * M).values
        a, b = X[:, g], X[:, h]
        diff = a.mean(axis=1) - b.mean(axis=1)
        within = np.r_[(a - a.mean(axis=1, keepdims=True)).ravel(), (b - b.mean(axis=1, keepdims=True)).ravel()]
        vw = np.mean(within ** 2) * len(g) / (len(g) - 1)
        vb = np.mean(diff ** 2)
        print(f"  w {w:.2f}  between {vb:.4f}  within {vw:.4f}  ratio {vb / vw:.3f}")
