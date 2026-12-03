"""low_intensity.py <andes dia_quant.parquet> <diann report.parquet>: on the precursors both tools quantify
in all 6 runs (key: stripped sequence, oxidations, charge), per species and per quintile of DIA-NN's mean
log2 quantity: the median log2 A/B ratio of each tool, its median |error|, the Spearman correlation of the
two tools' intensities, and each tool's median within-condition CV."""
import os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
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


def runs_of(w, c):
    return [r for r in w.columns if f"_{c}_" in r]


wa, wd = wide(a), wide(d)
full = wa.index[wa.notna().all(axis=1)].intersection(wd.index[wd.notna().all(axis=1)])
print("precursors in all 6 runs of both:", len(full))
sp = a.drop_duplicates("key").set_index("key").proteins.map(species).reindex(full)


def ratio(w):
    return w.loc[full, runs_of(w, "A")].mean(axis=1) - w.loc[full, runs_of(w, "B")].mean(axis=1)


def cv(w, keys):
    lin = 2 ** w.loc[keys]
    per = [lin[runs_of(w, c)].std(axis=1) / lin[runs_of(w, c)].mean(axis=1) for c in ("A", "B")]
    return pd.concat(per, axis=1).mean(axis=1)


ra, rd = ratio(wa), ratio(wd)
ia, idn = wa.loc[full].mean(axis=1), wd.loc[full].mean(axis=1)
for s in ("YEAST", "ECOLI", "HUMAN"):
    keys = full[(sp == s).values]
    quint = pd.qcut(idn[keys], 5, labels=False)
    ca, cd = cv(wa, keys), cv(wd, keys)
    print(f"{s} n {len(keys)}: quintile, log2 A/B andes | DIA-NN, |eps| andes | DIA-NN, Spearman, CV andes | DIA-NN")
    for k in range(5):
        kk = quint.index[quint == k]
        ea, ed = (ra[kk] - EXPECTED[s]).abs().median(), (rd[kk] - EXPECTED[s]).abs().median()
        rho = ia[kk].corr(idn[kk], method="spearman")
        print(f"  q{k}: {ra[kk].median():+.3f} | {rd[kk].median():+.3f}  {ea:.3f} | {ed:.3f}  {rho:.3f}  {ca[kk].median():.3f} | {cd[kk].median():.3f}")
