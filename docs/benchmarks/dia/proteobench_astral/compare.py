"""compare.py <andes dia_quant.parquet> <diann report.parquet>: quick score of both on all their precursors
and on the precursors both quantify in at least 3 runs (key: stripped sequence, oxidations, charge)."""
import os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import quick, species
a = pq.read_table(sys.argv[1]).to_pandas()
core = a.peptide.str.replace(r"^[A-Z-]\.|\.[A-Z-]$", "", regex=True)
a["key"] = core.str.replace(r"[+-][0-9.]+", "", regex=True) + "/" + core.str.count(r"\+15\.99").astype(str) + "/" + a.charge.astype(str)
d = pq.read_table(sys.argv[2]).to_pandas()
d = d[d["Q.Value"] <= 0.01].copy()
d["filename"] = d.Run.astype(str); d["peptide"] = d["Modified.Sequence"]; d["charge"] = d["Precursor.Charge"]
d["proteins"] = d["Protein.Names"].astype(str); d["quantity_normalized"] = d["Precursor.Normalised"].where(d["Precursor.Normalised"] > 0)
d["key"] = d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/" + d.charge.astype(str)
for t in (a, d):
    t["species"] = t.proteins.map(species)
def ok3(t):
    """Keys `quick` can score: a species, quantified in at least 3 runs, at least one of each condition."""
    p = t[(t.quantity_normalized > 0) & t.species.notna()]
    g = p.groupby("key").filename
    n, a, b = g.nunique(), g.agg(lambda f: f.str.contains("_A_").any()), g.agg(lambda f: f.str.contains("_B_").any())
    return set(n[(n >= 3) & a & b].index)
both = ok3(a) & ok3(d)
print(f"keys >=3 runs: andes {len(ok3(a))}, DIA-NN {len(ok3(d))}, both {len(both)}")
def show(name, t):
    runs = sorted(t.filename.unique())
    t = t.copy(); t["peptide"] = t["key"]; t["charge"] = 0
    n, med, by, cv = quick(t, "quantity_normalized", runs)
    h, y, ec, lh, ly, le = (by[k] for k in ("HUMAN", "YEAST", "ECOLI", "lH", "lY", "lE"))
    print(f"{name:16s} n {n}  median|eps| {med:.4f}  H {h:.4f}  Y {y:.4f}  E {ec:.4f}  CV {cv:.4f}  log2 H/Y/E {lh:.3f}/{ly:.3f}/{le:.3f}", flush=True)
show("andes all", a); show("DIA-NN all", d)
show("andes shared", a[a.key.isin(both)]); show("DIA-NN shared", d[d.key.isin(both)])
show("andes only", a[~a.key.isin(both)]); show("DIA-NN only", d[~d.key.isin(both)])
