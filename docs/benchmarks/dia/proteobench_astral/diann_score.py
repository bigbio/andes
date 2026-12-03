"""diann_score.py <report.parquet>: quick ProteoBench-like score of a DIA-NN report, per quantity column."""
import os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import quick, species
r = pq.read_table(sys.argv[1]).to_pandas()
print("columns:", [c for c in r.columns if "Q" in c or "Quant" in c or "Normal" in c])
r = r[r["Q.Value"] <= 0.01]
r["filename"] = r["Run"].astype(str)
r["peptide"] = r["Modified.Sequence"]; r["charge"] = r["Precursor.Charge"]
r["proteins"] = r["Protein.Names"].astype(str)
r["species"] = r.proteins.map(species)
runs = sorted(r.filename.unique())
for col in ("Precursor.Normalised", "Precursor.Quantity"):
    if col not in r: continue
    e = r.copy(); e["quantity_normalized"] = e[col].where(e[col] > 0)
    n, med, by, cv = quick(e, "quantity_normalized", runs)
    h, y, ec, lh, ly, le = (by[k] for k in ("HUMAN", "YEAST", "ECOLI", "lH", "lY", "lE"))
    print(f"{col}: n {n}  median|eps| {med:.4f}  H {h:.4f}  Y {y:.4f}  E {ec:.4f}  CV {cv:.4f}  log2 H/Y/E {lh:.3f}/{ly:.3f}/{le:.3f}", flush=True)
