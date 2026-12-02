"""error_parts.py <andes dia_quant.parquet> <diann report.parquet>: splits each tool's log2 A/B
error into a part that repeats in every replicate pair and a part that does not, on the precursors
both tools quantify in all 6 runs (key: stripped sequence, oxidations, charge).

Replicate k of A is paired with replicate k of B: R_k = log2 A_k - log2 B_k, k = 1..3. Within a
species and quintile of DIA-NN's mean log2 quantity, z_k = R_k minus the median of R_k there.
The covariance of z_k and z_l (k != l) over precursors estimates the variance of the error that
every pair repeats (interference, ion choice: anything precursor-specific that does not average
out over replicates). var(z_k) minus it estimates the replicate noise of one pair. The median
shift of the averaged ratio from the expected one is the species-level compression. z is
winsorised at its 99th percentile of |z| so that a few wild precursors do not decide the split."""
import os, sys, itertools, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import EXPECTED, species

a = pq.read_table(sys.argv[1]).to_pandas()
core = a.peptide.str.replace(r"^[A-Z-]\.|\.[A-Z-]$", "", regex=True)
a["key"] = core.str.replace(r"[+-][0-9.]+", "", regex=True) + "/" + core.str.count(r"\+15\.99").astype(str) + "/" + a.charge.astype(str)
a["q"] = a.quantity_normalized
cols = ["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "Precursor.Normalised"]
d = pq.read_table(sys.argv[2], columns=cols).to_pandas()
d = d[d["Q.Value"] <= 0.01].copy()
d["key"] = d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/" + d["Precursor.Charge"].astype(str)
d["filename"] = d.Run.astype(str)
d["q"] = d["Precursor.Normalised"]


def wide(t):
    t = t[t.q > 0]
    return np.log2(t.pivot_table(index="key", columns="filename", values="q", aggfunc="first"))


wa, wd = wide(a), wide(d)
full = wa.index[wa.notna().all(axis=1)].intersection(wd.index[wd.notna().all(axis=1)])
sp = a.drop_duplicates("key").set_index("key").proteins.map(species).reindex(full)
idn = wd.loc[full].mean(axis=1)
print("precursors in all 6 runs of both:", len(full))


def pairs(w):
    ra = sorted(c for c in w.columns if "_A_" in c)
    rb = sorted(c for c in w.columns if "_B_" in c)
    return [w.loc[full, x] - w.loc[full, y] for x, y in zip(ra, rb)]


parts = {"andes": pairs(wa), "DIA-NN": pairs(wd)}
print("species quintile | tool: shift, sd repeated, sd one-pair noise, repeated share of a 3-pair mean's variance")
for s in ("HUMAN", "YEAST", "ECOLI"):
    keys = full[(sp == s).values]
    quint = pd.qcut(idn[keys], 5, labels=False)
    for k in list(range(5)) + ["all"]:
        kk = keys if k == "all" else quint.index[quint == k]
        out = []
        for tool, rs in parts.items():
            r = [x[kk] for x in rs]
            shift = float(pd.concat(r, axis=1).mean(axis=1).median() - EXPECTED[s])
            z = [x - x.median() for x in r]
            lim = float(np.nanpercentile(np.abs(pd.concat(z)), 99))
            z = [x.clip(-lim, lim) for x in z]
            cov = np.mean([np.mean(z[i] * z[j]) for i, j in itertools.combinations(range(3), 2)])
            var = np.mean([np.mean(x * x) for x in z])
            noise = max(var - cov, 0.0)
            share = cov / (cov + noise / 3) if cov > 0 else 0.0
            out.append(f"{tool} {shift:+.3f} {np.sqrt(max(cov, 0)):.3f} {np.sqrt(noise):.3f} {share:.2f}")
        print(f"{s} q{k} n {len(kk)} | " + " | ".join(out))
