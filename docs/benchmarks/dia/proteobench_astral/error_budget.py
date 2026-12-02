"""error_budget.py <andes dia_quant.parquet> <diann report.parquet>: where each tool's log2 A/B error
comes from, on its own precursors and on the precursors both quantify (key: stripped sequence,
oxidations, charge), in >= 3 of the 6 runs as in the benchmark.

For a precursor, e = mean log2 A - mean log2 B - expected; ProteoBench's headline is median |e|.
Within a stratum and species:
  bias      the median of e: compression, or a normalisation offset for human
  total     1.4826 x MAD of e - bias (robust SD)
  noise     the replicate noise of e on the precursors with all 6 runs: v = sA^2 / 3 + sB^2 / 3
            (log2 within-condition variances) has mean var(e noise) and, for normal noise, median
            0.839 x it (chi-square, 4 df), so noise = sqrt(median v / 0.839), a typical-precursor
            scale like the MAD
  repeated  sqrt(total^2 - noise^2) on the 6-run precursors: error the replicates share
            (interference, ion choice, a wrong peak, compression that varies by precursor)
  tail      share of 6-run precursors whose v exceeds 4 x the median v (noisy precursors)
Counterfactual medians of |e|: "no bias" removes the median e of each species x intensity quintile
(all compression and normalisation offset); "drop wild run" removes, in a condition with 3 runs,
a run more than 1 log2 from the other two's mean when those two agree within 0.5 (label-free: it
uses only the replicates).
Strata: intensity quintile of the precursor's mean log2 quantity (within the tool), runs
quantified, and for andes the transfer rows by intensity and the fragment against the MS1 ratio
(each centred on its human median)."""
import os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import EXPECTED, species

CHI4_MEDIAN_OVER_MEAN = 0.839


def key_of_andes(a):
    core = a.peptide.str.replace(r"^[A-Z-]\.|\.[A-Z-]$", "", regex=True)
    return core.str.replace(r"[+-][0-9.]+", "", regex=True) + "/" + core.str.count(r"\+15\.99").astype(str) + "/" + a.charge.astype(str)


def load_andes(path):
    a = pq.read_table(path).to_pandas()
    a["key"] = key_of_andes(a)
    a["species"] = a.proteins.map(species)
    a["xfer"] = (a.evidence_type == "transfer").astype(float)
    return a[["key", "species", "filename", "quantity_normalized", "quantity_frag", "quantity_ms1", "xfer"]]


def load_diann(path):
    cols = ["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "Protein.Names",
            "Precursor.Normalised"]
    d = pq.read_table(path, columns=cols).to_pandas()
    d = d[d["Q.Value"] <= 0.01]
    return pd.DataFrame({
        "key": d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/"
        + d["Precursor.Charge"].astype(str),
        "species": d["Protein.Names"].astype(str).map(species),
        "filename": d.Run.astype(str),
        "quantity_normalized": d["Precursor.Normalised"].where(d["Precursor.Normalised"] > 0),
    })


def wide(t, col):
    t = t[t.species.isin(EXPECTED.keys())]
    w = t.pivot_table(index=["key", "species"], columns="filename", values=col, aggfunc="first")
    lw = np.log2(w.where(w > 0))
    a_runs = sorted(c for c in lw.columns if "_A_" in c)
    b_runs = sorted(c for c in lw.columns if "_B_" in c)
    return lw[a_runs], lw[b_runs]


def drop_wild(l):
    """Mask a run more than 1 log2 from the mean of the condition's other two when they agree."""
    x = l.to_numpy().copy()
    if x.shape[1] != 3:
        return l
    full = ~np.isnan(x).any(axis=1)
    for k in range(3):
        o = [j for j in range(3) if j != k]
        m = x[:, o].mean(axis=1)
        agree = np.abs(x[:, o[0]] - x[:, o[1]]) <= 0.5
        wild = full & agree & (np.abs(x[:, k] - m) > 1.0)
        x[wild, k] = np.nan
    return pd.DataFrame(x, index=l.index, columns=l.columns)


def per_precursor(t, col="quantity_normalized"):
    la, lb = wide(t, col)
    n = la.notna().sum(axis=1) + lb.notna().sum(axis=1)
    p = pd.DataFrame({"n": n, "na": la.notna().sum(axis=1), "nb": lb.notna().sum(axis=1)})
    p["lr"] = la.mean(axis=1) - lb.mean(axis=1)
    p["level"] = pd.concat([la, lb], axis=1).mean(axis=1)
    p["v"] = la.var(axis=1, ddof=1) / p.na + lb.var(axis=1, ddof=1) / p.nb
    da, db = drop_wild(la), drop_wild(lb)
    p["lr_dw"] = da.mean(axis=1) - db.mean(axis=1)
    p["n_dropped"] = (la.notna().sum(axis=1) - da.notna().sum(axis=1)) + (lb.notna().sum(axis=1) - db.notna().sum(axis=1))
    p = p[(p.n >= 3) & p.lr.notna()].reset_index()
    exp = p.species.map(EXPECTED)
    p["e"] = p.lr - exp
    p["e_dw"] = p.lr_dw - exp
    p["q5"] = pd.qcut(p.level, 5, labels=False)
    return p


def robust_sd(x):
    return 1.4826 * (x - x.median()).abs().median()


def line(p, label):
    out = f"{label}: n {len(p)}, median |e| {p.e.abs().median():.4f}"
    if len(p) >= 30:
        nb = (p.e - p.groupby(["species", "q5"]).e.transform("median")).abs().median()
        out += f", no bias {nb:.4f}, drop wild run {p.e_dw.abs().median():.4f} ({(p.n_dropped > 0).mean():.1%} of precursors lose a run)"
    print(out)
    for s in EXPECTED:
        g = p[p.species == s]
        if len(g) < 30:
            continue
        bias = g.e.median()
        g6 = g[g.n == 6]
        tot6 = robust_sd(g6.e) if len(g6) >= 30 else np.nan
        v = g6.v.dropna()
        noise = np.sqrt(v.median() / CHI4_MEDIAN_OVER_MEAN) if len(v) >= 30 else np.nan
        rep = np.sqrt(max(tot6 ** 2 - noise ** 2, 0.0)) if np.isfinite(noise) else np.nan
        tail = (v > 4 * v.median()).mean() if len(v) else np.nan
        print(f"    {s[0]} n {len(g):6d} |e| {g.e.abs().median():.3f} bias {bias:+.3f} total {robust_sd(g.e):.3f} | "
              f"6 runs: total {tot6:.3f} noise {noise:.3f} repeated {rep:.3f} tail {tail:.1%}")


def report(p, name, extra=None):
    print(f"\n######## {name}")
    line(p, "all")
    for k in range(5):
        g = p[p.q5 == k]
        line(g, f"intensity quintile {k + 1} (log2 {g.level.min():.1f}-{g.level.max():.1f})")
    for n in (3, 4, 5, 6):
        line(p[p.n == n], f"{n} runs")
    if extra is not None:
        extra(p)


def main():
    a, d = load_andes(sys.argv[1]), load_diann(sys.argv[2])
    pa, pd_ = per_precursor(a), per_precursor(d)
    pa["xf"] = pa.key.map(a.groupby("key").xfer.mean())

    def centred(col):
        f = per_precursor(a, col)
        f["lr"] = f.lr - f[f.species == "HUMAN"].lr.median()
        return f.set_index("key").lr

    pa["lr_frag"], pa["lr_ms1"] = pa.key.map(centred("quantity_frag")), pa.key.map(centred("quantity_ms1"))

    def andes_extra(p):
        print("transfer rows, median |e| by intensity quintile (none / some / at least half; n):")
        for k in range(5):
            g = p[p.q5 == k]
            parts = [g[g.xf == 0], g[(g.xf > 0) & (g.xf < 0.5)], g[g.xf >= 0.5]]
            print(f"    Q{k + 1}: " + " / ".join(f"{h.e.abs().median():.3f}" for h in parts)
                  + "; n " + " / ".join(str(len(h)) for h in parts))
        g = p.dropna(subset=["lr_ms1", "lr_frag"]).copy()
        g["gap"] = (g.lr_frag - g.lr_ms1).abs()
        q = pd.qcut(g.gap, 4, labels=False)
        exp = g.species.map(EXPECTED)
        for k in range(4):
            h, x = g[q == k], exp[q == k]
            print(f"fragment vs MS1 ratio gap quartile {k + 1} ({h.gap.min():.2f}-{h.gap.max():.2f}): n {len(h)}, "
                  f"median |e| fragment {(h.lr_frag - x).abs().median():.3f}, MS1 {(h.lr_ms1 - x).abs().median():.3f}, "
                  f"reported {h.e.abs().median():.3f}")

    report(pa, "andes, own precursors", andes_extra)
    report(pd_, "DIA-NN, own precursors")
    both = set(pa.key) & set(pd_.key)
    report(pa[pa.key.isin(both)], f"andes, shared ({len(both)})")
    report(pd_[pd_.key.isin(both)], f"DIA-NN, shared ({len(both)})")


if __name__ == "__main__":
    main()
