"""Scores of a cross-link quantification table against a design with a known answer.

Every arm goes through the same steps, so that tools are compared on their quantities and not
on their downstream defaults:

1. Roll-up of precursors into residue pairs: Tukey median polish of log2 quantities over the
   precursors x runs of a residue pair (the protein roll-up of docs/benchmarks/quant-eval), or the
   sum of the precursor quantities of a run.
2. No normalisation unless the dataset asks for it (datasets.json `normalise`): in a dilution
   series of cross-linked protein the change is the signal, and a global normalisation would
   remove it. When it is on, `run_shifts` centres the runs by quant-eval's rule.
3. The statistics of quant-eval: moderated t (empirical Bayes variance prior) and
   Benjamini-Hochberg.
"""
import functools
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "quant-eval"))
from quant_eval.de import de_table  # noqa: E402
from quant_eval.rollup import median_polish  # noqa: E402

DE_Q = 0.05
WITHIN = 1.0
MIN_REPLICATES = 2
# Percentile bootstrap of the median errors over residue pairs: resamples and a fixed seed, so
# that a result file is the same on every run.
BOOTSTRAP_RESAMPLES = 2000
BOOTSTRAP_SEED = 0
QUANT_Q_LEVELS = (0.01, 0.05)
# The q-value limits of an absence design, where the transfer q-value is calibrated: from the
# usual thresholds up to every scored transfer.
ABSENCE_Q_LEVELS = (0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0)
NORMALISE_MIN_COMPLETE = 200
NORMALISE_FALLBACK_SHARE = 0.9
# The channel column of a labelled table (xlq/table.py), and the separator of a precursor and its
# channel in a matrix row.
CHANNEL = "channel"
CHANNEL_SEP = "#channel="
# The optional ratio columns of a labelled table (xlq/table.py): the log2 ratio of a row's channel
# over the table's first channel, and the identification status of each channel.
LOG2_RATIO = "log2_ratio"
LOG2_RATIO_BASE_CHANNEL = 1
CHANNEL_STATUS = "channel_status"
CHANNEL_IDENTIFIED = "identified"


def _quiet(fn):
    """Run `fn` without the NaN RuntimeWarnings of all-missing rows and columns, which are expected."""
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return fn(*args, **kwargs)
    return wrapper


def row_ids(df):
    """The row of each value in a precursor x run matrix: its precursor or, in a table of a
    labelled reagent family (a `channel` column with values), its precursor and channel.

    The channels of a labelled precursor are separate quantities of one run (light and heavy
    forms of the cross-link), so they are separate rows, never one cell."""
    if CHANNEL in df.columns and df[CHANNEL].notna().any():
        tag = df[CHANNEL].map(lambda c: "" if pd.isna(c) else f"{CHANNEL_SEP}{int(c)}")
        return df["precursor"].astype(str) + tag
    return df["precursor"]


@_quiet
def log_matrix(df, runs, rollup="median-polish"):
    """Residue pair x run log2 matrix (NaN where a run has no value). In a labelled table the
    channels of a precursor are rows of their own (`row_ids`); `labelled` reads each channel
    apart."""
    out = {}
    for rp, sub in df.groupby("residue_pair"):
        P = sub.assign(row=row_ids(sub)).pivot(index="row", columns="run", values="quantity").reindex(columns=runs)
        L = np.log2(P.to_numpy(dtype=float))
        if rollup == "sum":
            s = np.nansum(P.to_numpy(dtype=float), axis=0)
            row = np.where(np.isfinite(L).any(axis=0), np.log2(np.where(s > 0, s, np.nan)), np.nan)
        elif rollup == "median-polish":
            row = median_polish(L)
        else:
            raise ValueError(f"unknown roll-up {rollup!r}")
        out[rp] = row
    return pd.DataFrame.from_dict(out, orient="index", columns=runs).astype(float)


@_quiet
def precursor_matrix(df, runs):
    """Precursor x run log2 matrix; in a labelled table one row per precursor and channel
    (`row_ids`)."""
    P = df.assign(row=row_ids(df)).pivot(index="row", columns="run", values="quantity").reindex(columns=runs)
    return np.log2(P.astype(float))


@_quiet
def run_shifts(M, runs):
    """Per-run log2 shift that centres the runs of a residue pair x run matrix.

    The rule of quant-eval's `normalise`, on a matrix: the run medians are taken over the rows with
    a value in every run (in at least 90 % of the runs when fewer than 200 rows have all), and the
    shift of a run is its median minus the median of the run medians. Subtract the result from the
    residue-pair and the precursor matrices alike.
    """
    if M.empty:
        return pd.Series(0.0, index=runs)
    n = np.isfinite(M[runs].to_numpy(dtype=float)).sum(axis=1)
    rows = n == len(runs)
    if rows.sum() < NORMALISE_MIN_COMPLETE:
        rows = n >= NORMALISE_FALLBACK_SHARE * len(runs)
    if not rows.any():
        raise ValueError("normalise: no residue pair has a value in at least 90 % of the runs")
    med = M.loc[rows, runs].median(axis=0)
    med = med.fillna(med.median())
    return med - float(med.median())


def depth(df, M):
    """Counts of precursors, residue pairs and rows, identified and transferred."""
    ident = df[df["evidence"] == "identified"]
    return {
        "precursors": int(df["precursor"].nunique()),
        "residue_pairs": int(np.isfinite(M.to_numpy(dtype=float)).any(axis=1).sum()),
        "residue_pairs_identified": int(ident["residue_pair"].nunique()),
        "rows": int(len(df)),
        "rows_identified": int(len(ident)),
        "rows_transferred": int((df["evidence"] == "transferred").sum()),
    }


def identified_per_run(df, runs):
    """The rows of each run that rest on an identification in that run.

    These counts do not depend on the quantities: in a dilution series they follow the amount
    each run delivers to the instrument, and a level whose runs have fewer identifications than
    a lower level read low for a reason of the samples, not of the quantification.
    """
    ident = df[df["evidence"] == "identified"].groupby("run").size()
    return {r: int(ident.get(r, 0)) for r in runs}


def values_per_run(df, runs):
    """The rows of each run, identified or transferred."""
    n = df.groupby("run").size()
    return {r: int(n.get(r, 0)) for r in runs}


# Residue pairs this many runs short of every run are counted as nearly complete.
NEARLY_COMPLETE_MISSING = 3


def missing_by_level(M, level_of):
    """Where the residue pairs that lack a value in at most `NEARLY_COMPLETE_MISSING` runs, but in
    at least one, lack it: the number of missing values at each level, the residue pairs counted
    and those with a value in every run."""
    runs = list(M.columns)
    present = M.notna()
    n = present.sum(axis=1)
    near = present[(n < len(runs)) & (n >= len(runs) - NEARLY_COMPLETE_MISSING)]
    counts = {}
    for run in runs:
        key = f"{level_of[run]:g}"
        counts[key] = counts.get(key, 0) + int((~near[run]).sum())
    return {"residue_pairs": int(len(near)), "complete": int((n == len(runs)).sum()),
            "missing": {k: counts[k] for k in sorted(counts, key=float)}}


def _row_mean(X):
    """Mean of the finite values of each row; NaN for a row without any."""
    fin = np.isfinite(X)
    n = fin.sum(axis=1)
    s = np.where(fin, X, 0.0).sum(axis=1)
    return np.where(n > 0, s / np.maximum(n, 1), np.nan)


def _row_cv(V):
    """Sample CV (ddof 1) of the finite values of each row; NaN for a row with fewer than two."""
    fin = np.isfinite(V)
    n = fin.sum(axis=1)
    m = _row_mean(V)
    ss = np.where(fin, (V - m[:, None]) ** 2, 0.0).sum(axis=1)
    sd = np.sqrt(ss / np.maximum(n - 1, 1))
    return np.where(n >= MIN_REPLICATES, sd / m, np.nan)


def _ci95(err, stat):
    """95 % percentile-bootstrap interval of `stat` over the residue pairs of `err`."""
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    boot = [stat(rng.choice(err, len(err))) for _ in range(BOOTSTRAP_RESAMPLES)]
    return [round(float(np.quantile(boot, 0.025)), 4), round(float(np.quantile(boot, 0.975)), 4)]


def _spread(err):
    """Median absolute deviation of log2 errors from their median."""
    return np.median(np.abs(err - np.median(err)))


def _summary(err):
    """Median error, median absolute error and share within 2x of log2 errors over residue pairs,
    and `spread`, the median absolute deviation of the errors from their median; the medians with
    95 % bootstrap intervals (`*_ci95`).

    The spread needs no truth about how much of the sample reached the instrument: every
    cross-link of a dilution level changes by the same factor, so a level that delivered more or
    less than its nominal amount shifts the median error but not the spread around it."""
    err = np.asarray(err, float)
    if len(err) == 0:
        return {"n": 0, "median_error": None, "median_abs_error": None, "within_2x": None, "spread": None,
                "median_error_ci95": None, "median_abs_error_ci95": None, "spread_ci95": None}
    return {
        "n": int(len(err)),
        "median_error": round(float(np.median(err)), 4),
        "median_abs_error": round(float(np.median(np.abs(err))), 4),
        "within_2x": round(float(np.mean(np.abs(err) <= WITHIN)), 4),
        "spread": round(float(_spread(err)), 4),
        "median_error_ci95": _ci95(err, np.median),
        "median_abs_error_ci95": _ci95(err, lambda e: np.median(np.abs(e))),
        "spread_ci95": _ci95(err, _spread),
    }


@_quiet
def dilution(M, level_of, reference_level, injections=MIN_REPLICATES):
    """Accuracy of the log2 ratios of each dilution level against the reference level.

    For a residue pair with at least `injections` values at a level and at the reference, the
    observed log2 ratio is the difference of the replicate means and the expected one is
    log2(level / reference). Also: the least-squares slope of observed on expected (1 means no
    ratio compression; a shift common to every level, such as a reference level that reads low,
    goes into the intercept) and, per level, the share of residue pairs called changed at BH 5 %
    with the expected sign. `run_offsets` shows whether an injection differs from its replicates.

    `injections` is the number of runs every level must have, MIN_REPLICATES unless the design
    has one injection per level (1). With one, a ratio is that of two single values and nothing
    is tested for a change (the `de_*` fields are null).

    `steps` gives the same error summary for each pair of neighbouring levels, the reference
    among them, over the residue pairs with at least `injections` values at both: the observed
    log2 ratio of the higher to the lower level against the expected one. A level that reads low
    or high as a whole then shows in the two steps that touch it and nowhere else, whereas it
    shifts every ratio when it is the reference.
    """
    if injections not in (1, MIN_REPLICATES):
        raise ValueError(f"dilution: injections must be 1 or {MIN_REPLICATES}, not {injections}")
    runs = list(M.columns)
    per_level_runs = {}
    for r in runs:
        per_level_runs.setdefault(level_of[r], []).append(r)
    if reference_level not in per_level_runs:
        raise ValueError(f"dilution: no run has the reference level {reference_level:g} "
                         f"(levels: {', '.join(f'{v:g}' for v in sorted(per_level_runs))})")
    thin = [f"{lvl:g}" for lvl, rs in sorted(per_level_runs.items()) if len(rs) < injections]
    if thin:
        raise ValueError(f"dilution: fewer than {injections} runs at level(s) {', '.join(thin)}")
    ref = per_level_runs[reference_level]
    levels = sorted(set(per_level_runs) - {reference_level})
    X = M.to_numpy(dtype=float)
    ref_cols = [runs.index(r) for r in ref]
    ok_ref = np.isfinite(X[:, ref_cols]).sum(axis=1) >= injections
    mean_ref = _row_mean(X[:, ref_cols])
    per_level, xs, ys, at_all = {}, [], [], ok_ref.copy()
    for lvl in levels:
        lvl_runs = per_level_runs[lvl]
        cols = [runs.index(r) for r in lvl_runs]
        ok = ok_ref & (np.isfinite(X[:, cols]).sum(axis=1) >= injections)
        at_all &= ok
        expected = math.log2(lvl / reference_level)
        obs = _row_mean(X[ok][:, cols]) - mean_ref[ok]
        s = _summary(obs - expected)
        s["expected_log2"] = round(expected, 4)
        if injections >= MIN_REPLICATES:
            T = de_table(M, ref, lvl_runs, {}, lambda _: np.nan)
            hit = (T["q"] <= DE_Q) & (np.sign(T["fc"]) == np.sign(expected))
            s["de_tested"] = int(len(T))
            s["de_called_expected_sign"] = int(hit.sum())
            s["de_share"] = round(float(hit.mean()), 4) if len(T) else None
        else:
            s["de_tested"] = s["de_called_expected_sign"] = s["de_share"] = None
        per_level[f"{lvl:g}"] = s
        xs.extend([expected] * int(ok.sum()))
        ys.extend(obs.tolist())
    slope = float(np.polyfit(xs, ys, 1)[0]) if len(set(xs)) > 1 else None
    steps = {}
    ordered = sorted(per_level_runs)
    for low, high in zip(ordered, ordered[1:]):
        lo_cols = [runs.index(r) for r in per_level_runs[low]]
        hi_cols = [runs.index(r) for r in per_level_runs[high]]
        ok = ((np.isfinite(X[:, lo_cols]).sum(axis=1) >= injections)
              & (np.isfinite(X[:, hi_cols]).sum(axis=1) >= injections))
        expected = math.log2(high / low)
        s = _summary(_row_mean(X[ok][:, hi_cols]) - _row_mean(X[ok][:, lo_cols]) - expected)
        s["expected_log2"] = round(expected, 4)
        steps[f"{low:g}>{high:g}"] = s
    return {
        "reference_level": reference_level,
        "levels": per_level,
        "steps": steps,
        "residue_pairs_at_every_level": int(at_all.sum()),
        "slope": round(slope, 4) if slope is not None else None,
    }


@_quiet
def step_errors(M, level_of, injections=MIN_REPLICATES):
    """Per step between neighbouring levels, the error of each residue pair's step (the log2
    ratio of the higher to the lower level against the expected one), as a Series indexed by
    residue pair, over the residue pairs with at least `injections` values at both levels: the
    values behind `dilution(...)["steps"]`."""
    runs = list(M.columns)
    per_level = {}
    for r in runs:
        per_level.setdefault(level_of[r], []).append(r)
    X = M.to_numpy(dtype=float)
    out = {}
    ordered = sorted(per_level)
    for low, high in zip(ordered, ordered[1:]):
        lo = [runs.index(r) for r in per_level[low]]
        hi = [runs.index(r) for r in per_level[high]]
        ok = (np.isfinite(X[:, lo]).sum(axis=1) >= injections) & (np.isfinite(X[:, hi]).sum(axis=1) >= injections)
        err = _row_mean(X[ok][:, hi]) - _row_mean(X[ok][:, lo]) - math.log2(high / low)
        out[f"{low:g}>{high:g}"] = pd.Series(err, index=M.index[ok])
    return out


@_quiet
def precision(M, groups):
    """Replicate CV (linear scale) and completeness per group of replicate runs."""
    out = {}
    for name, runs in groups.items():
        V = 2 ** M[runs].to_numpy(dtype=float)
        n = np.isfinite(V).sum(axis=1)
        present = n > 0
        complete = n == len(runs)
        cv = _row_cv(V)
        with_cv = complete & (n >= MIN_REPLICATES)
        out[name] = {
            "runs": len(runs),
            "quantified": int(present.sum()),
            "complete": int(complete.sum()),
            "completeness": round(float(complete.sum() / present.sum()), 4) if present.any() else None,
            "median_cv_complete": round(float(np.median(cv[with_cv])), 4) if with_cv.any() else None,
            "median_cv_2plus": round(float(np.median(cv[n >= MIN_REPLICATES])), 4) if (n >= MIN_REPLICATES).any() else None,
        }
    return out


@_quiet
def run_offsets(P, groups):
    """Injection-to-injection offsets inside each group of replicate runs.

    P is the precursor x run log2 matrix. The offset of a run is the median, over the precursors
    with at least MIN_REPLICATES values in its group, of the run's value minus that precursor's
    mean over the group. `spread` is the largest minus the smallest offset of the group: a large
    spread names an injection whose amount or signal differed from its replicates. `cv` is the
    CV (linear scale) that the offsets alone give a precursor measured without other error.
    """
    out = {}
    for name, runs in groups.items():
        X = P[runs].to_numpy(dtype=float)
        X = X[np.isfinite(X).sum(axis=1) >= MIN_REPLICATES]
        if not len(X):
            out[name] = {"offsets": {r: None for r in runs}, "spread": None, "cv": None}
            continue
        D = X - _row_mean(X)[:, None]
        offsets = {}
        for i, r in enumerate(runs):
            col = D[np.isfinite(D[:, i]), i]
            offsets[r] = round(float(np.median(col)), 4) if len(col) else None
        seen = [v for v in offsets.values() if v is not None]
        linear = 2.0 ** np.array(seen)
        cv = float(linear.std(ddof=1) / linear.mean()) if len(seen) >= MIN_REPLICATES else None
        out[name] = {"offsets": offsets, "spread": round(max(seen) - min(seen), 4) if seen else None,
                     "cv": round(cv, 4) if cv is not None else None}
    return out


def centre_runs(P, offsets):
    """P with the offset of each run, from `run_offsets`, subtracted; a run without an offset
    is left as it is.

    For replicates whose runs differ in overall signal, such as separate cross-linking reactions,
    this is a robust normalisation: each run is shifted by the median deviation of its precursors
    from their group means, so neither the choice of rows nor a few outlying precursors set it.
    """
    out = P.copy()
    for group in offsets.values():
        for run, offset in group["offsets"].items():
            if offset is not None and run in out.columns:
                out[run] = out[run] - offset
    return out


def _peak_key(df):
    """The precursor of a row independent of a tool's own key: both bare peptides with their link
    sites, in a fixed order, and the charge."""
    a = df["alpha_peptide"].astype(str) + "@" + df["alpha_site"].astype(str)
    b = df["beta_peptide"].astype(str) + "@" + df["beta_site"].astype(str)
    first = np.where(a <= b, a, b)
    second = np.where(a <= b, b, a)
    return pd.Series(first, index=df.index) + "|" + pd.Series(second, index=df.index) + "/" + \
        df["charge"].astype(int).astype(str)


SAME_PEAK_COLUMNS = ("alpha_peptide", "alpha_site", "beta_peptide", "beta_site", "charge", "mono_mz", "apex_rt_s")
SAME_PEAK_MZ_PPM = 10.0


def same_peak_steps(a, b, level_of, injections=MIN_REPLICATES):
    """The dilution steps of two tools on the values they both measure at one peak.

    A row of `a` and a row of `b` are one measurement when they name the same peptides, link
    sites and charge in the same run, their precursor m/z agree within SAME_PEAK_MZ_PPM (so that
    the same modified form is meant, not, say, the oxidised form of one tool and the plain form
    of the other), each tool has one row of that form (key and m/z to 0.01) in the run, and the
    apex of `a` lies within the peak bounds of `b`; a row that so matches more than one row of the
    other tool in its run is ambiguous and left out (`ambiguous_pairs`), so that every pair is one
    to one. A level's coverage counts distinct runs. A precursor is the pair of the two tools' own
    `precursor` keys, which name one precursor at every level: the m/z only decides, run by run,
    which rows are one measurement, so a measured m/z that differs a little between runs does
    not split a precursor. On those rows each tool's step between neighbouring levels is
    summarised per precursor (the means of its log2 values at the two levels, against the
    expected ratio), with the bootstrap intervals of `_summary`; the precursors need
    `injections` matched values at both levels (as for `dilution`). `contrast` is, per step, the
    paired bootstrap interval of the difference of the two tools' median errors and of their
    spreads, the precursors resampled jointly (`paired_contrast`). Differences between the tools
    here are differences of measurement, not of which values each reports; the intervals are of
    these runs, not of independent dilution experiments.
    """
    need_a = [c for c in SAME_PEAK_COLUMNS if c not in a.columns]
    need_b = [c for c in (*SAME_PEAK_COLUMNS, "rt_start_s", "rt_stop_s") if c not in b.columns]
    if need_a or need_b:
        raise ValueError(f"same peak: missing columns {need_a or need_b}")
    sides = []
    for df, side, cols in ((a, "a", ["quantity", "apex_rt_s"]), (b, "b", ["quantity", "rt_start_s", "rt_stop_s"])):
        mz = pd.to_numeric(df["mono_mz"], errors="coerce")
        df = df.assign(key=_peak_key(df), mz=mz, form=_peak_key(df) + "@" + mz.round(2).map("{:.2f}".format))
        n = df.groupby(["run", "form"])["form"].transform("size")
        df = df[n == 1][["run", "key", "precursor", "form", "mz", *cols]]
        sides.append(df.rename(columns={c: f"{c}_{side}" for c in ("precursor", "form", "mz", *cols)}))
    j = sides[0].merge(sides[1], on=["run", "key"])
    same_form = (j["mz_a"] - j["mz_b"]).abs() <= j["mz_a"] * SAME_PEAK_MZ_PPM * 1e-6
    other_form = int((~same_form).sum())
    j = j[same_form]
    j = j[(j["apex_rt_s_a"] >= j["rt_start_s_b"]) & (j["apex_rt_s_a"] <= j["rt_stop_s_b"])]
    ambiguous = j.duplicated(["run", "form_a"], keep=False) | j.duplicated(["run", "form_b"], keep=False)
    j = j[~ambiguous]
    j = j.assign(level=j["run"].map(level_of),
                 key=j["precursor_a"].astype(str) + "\t" + j["precursor_b"].astype(str))
    out = {"rows": int(len(j)), "precursors": int(j["key"].nunique()), "pairs_of_other_forms": other_form,
           "ambiguous_pairs": int(ambiguous.sum()), "steps": {}}
    levels = sorted(set(level_of.values()))
    for low, high in zip(levels, levels[1:]):
        step, errors = {}, {}
        for side in ("a", "b"):
            v = j.assign(v=np.log2(j[f"quantity_{side}"]))
            at = v[v["level"].isin([low, high])]
            n = at.groupby(["key", "level"])["run"].nunique().unstack()
            m = at.groupby(["key", "level"])["v"].mean().unstack()
            if low not in m.columns or high not in m.columns:
                step[side] = _summary([])
                continue
            ok = (n[low] >= injections) & (n[high] >= injections)
            errors[side] = m.loc[ok, high] - m.loc[ok, low] - math.log2(high / low)
            step[side] = _summary(errors[side].to_numpy())
        if len(errors) == 2:
            step["contrast"] = paired_contrast(errors["a"], errors["b"])
        step["expected_log2"] = round(math.log2(high / low), 4)
        out["steps"][f"{low:g}>{high:g}"] = step
    return out


def same_peak_against(a, b, level_of, reference_level, injections=MIN_REPLICATES):
    """`same_peak_steps` of every level against `reference_level` instead of its neighbour: per
    level, the error of the step between it and the reference (higher over lower, against the
    expected ratio) over the precursors both tools measure at one peak at both. A step error between neighbours can be one tool's local mistake
    that the next step cancels; the ratio to a common reference shows how far each level is off
    across the range."""
    out = {}
    for lvl in sorted(set(level_of.values()) - {reference_level}):
        sub = {r: l for r, l in level_of.items() if l in (lvl, reference_level)}
        pair = same_peak_steps(a[a["run"].isin(sub)], b[b["run"].isin(sub)], sub, injections)
        step = f"{min(lvl, reference_level):g}>{max(lvl, reference_level):g}"
        out[f"{lvl:g}"] = pair["steps"][step]
    return out


def paired_contrast(a, b):
    """The difference of two tools' median errors and of their spreads (a minus b), on the
    precursors or residue pairs both have (`a` and `b` are Series indexed by them), with 95 %
    percentile-bootstrap intervals that resample those keys jointly, so that what the two tools
    share is not counted twice as independent noise. A key listed twice counts once."""
    a, b = a[~a.index.duplicated()], b[~b.index.duplicated()]
    keys = a.index.intersection(b.index)
    x, y = a.loc[keys].to_numpy(float), b.loc[keys].to_numpy(float)
    if len(keys) == 0:
        return {"n": 0, "median_error_difference": None, "median_error_difference_ci95": None,
                "spread_difference": None, "spread_difference_ci95": None}
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = [rng.integers(0, len(x), len(x)) for _ in range(BOOTSTRAP_RESAMPLES)]

    def interval(stat):
        boot = [stat(x[i]) - stat(y[i]) for i in draws]
        return [round(float(np.quantile(boot, 0.025)), 4), round(float(np.quantile(boot, 0.975)), 4)]

    return {"n": int(len(keys)),
            "median_error_difference": round(float(np.median(x) - np.median(y)), 4),
            "median_error_difference_ci95": interval(np.median),
            "spread_difference": round(float(_spread(x) - _spread(y)), 4),
            "spread_difference_ci95": interval(_spread)}


def split_halves(runs):
    """Two halves of a list of runs in injection order: 1st, 4th, 5th, 8th, ... against 2nd, 3rd,
    6th, 7th, ... (ABBA). A drift that is linear in the injection order cancels between them when
    the number of runs is a multiple of four, and is a fifth of one injection step for ten runs;
    an odd/even split would leave a whole step."""
    first = [r for i, r in enumerate(runs) if i % 4 in (0, 3)]
    second = [r for i, r in enumerate(runs) if i % 4 in (1, 2)]
    return first, second


@_quiet
def null_calls(M, groups):
    """Differential calls between two halves of each replicate group: all are false.

    The halves are those of `split_halves`, so that drift over the injection order is not a
    difference between them; the runs of a group must be listed in injection order.
    """
    out = {}
    for name, runs in groups.items():
        if len(runs) < 2 * MIN_REPLICATES:
            continue
        first, second = split_halves(runs)
        T = de_table(M, first, second, {}, lambda _: np.nan)
        out[name] = {"tested": int(len(T)), "false_calls": int((T["q"] <= DE_Q).sum())}
    return out


def transfers(df, absent, levels=QUANT_Q_LEVELS):
    """False-transfer rate where the truth says a residue pair cannot be in a run.

    `absent(row)` returns True (the residue pair cannot be in that run's sample), False (it can) or
    None (no truth for that run). Rate = transferred rows of absent residue pairs / transferred rows
    in the runs with a truth. Identified rows of absent residue pairs are identification errors and
    are counted apart. `by_run` gives both counts of each run with a truth. With a `quant_q`
    column, the transferred rows, the false transfers and their rate are also given at each limit
    of `levels`, and per run in `at_quant_q_by_run`. Where only some false transfers are known, the rate is a lower bound of the false
    share in this one experiment. It is evidence about the q-value, not a test of it: an FDR is
    controlled in expectation, and the false share of one experiment may exceed it.
    """
    flags = df.apply(absent, axis=1)
    has = flags.notna()
    d = df[has].assign(absent=flags[has].astype(bool))
    tr = d[d["evidence"] == "transferred"]
    ident = d[d["evidence"] == "identified"]
    out = {
        "runs_with_truth": int(d["run"].nunique()),
        "transferred": int(len(tr)),
        "false_transfers": int(tr["absent"].sum()),
        "false_transfer_rate": round(float(tr["absent"].mean()), 4) if len(tr) else None,
        "identified": int(len(ident)),
        "identified_absent": int(ident["absent"].sum()),
        "by_run": {
            run: {"transferred": int((g["evidence"] == "transferred").sum()),
                  "false_transfers": int((g["absent"] & (g["evidence"] == "transferred")).sum()),
                  "identified": int((g["evidence"] == "identified").sum()),
                  "identified_absent": int((g["absent"] & (g["evidence"] == "identified")).sum())}
            for run, g in d.groupby("run", sort=True)
        },
    }
    if levels and "quant_q" in d.columns and len(tr):
        q = pd.to_numeric(tr["quant_q"], errors="coerce")
        out["at_quant_q"] = {
            f"{lim:g}": {"transferred": int((q <= lim).sum()),
                         "false_transfers": int(tr.loc[q <= lim, "absent"].sum()),
                         "false_transfer_rate": round(float(tr.loc[q <= lim, "absent"].mean()), 4) if (q <= lim).any() else None}
            for lim in levels
        }
        out["at_quant_q_by_run"] = {
            f"{lim:g}": {run: {"transferred": int(len(g)), "false_transfers": int(g["absent"].sum())}
                         for run, g in tr[q <= lim].groupby("run", sort=True)}
            for lim in levels
        }
    return out


def _rounded(x):
    return None if x is None or not np.isfinite(x) else round(float(x), 4)


def ratio_levels(ratios, level_of, replicate_of):
    """Per level of a labelled design, the log2 ratios of its runs against the expected one.

    `ratios` has a `run` and a `log2_ratio` column, one row per value (a precursor or a residue
    pair in a run). Per level: the count, median and interquartile range, the median absolute
    deviation from the expected log2 ratio, the median of each replicate run, and the range and
    sample SD of those replicate medians. Over the levels: the least-squares slope and intercept
    of the level medians, and of the replicate medians, on the expected log2 ratios (1 and 0
    mean neither compression nor bias)."""
    r = ratios[np.isfinite(ratios["log2_ratio"].to_numpy(dtype=float))]
    r = r.assign(level=r["run"].map(level_of))
    out, medians, rep_points = {}, [], []
    for lvl in sorted(set(level_of.values())):
        sub = r[r["level"] == lvl]
        v = sub["log2_ratio"].to_numpy(dtype=float)
        reps = {}
        for run in sorted((x for x in level_of if level_of[x] == lvl), key=lambda x: str(replicate_of[x])):
            rv = sub.loc[sub["run"] == run, "log2_ratio"].to_numpy(dtype=float)
            med = float(np.median(rv)) if len(rv) else None
            reps[str(replicate_of[run])] = {"n": int(len(rv)), "median": _rounded(med)}
            if med is not None:
                rep_points.append((lvl, med))
        rep_meds = [x["median"] for x in reps.values() if x["median"] is not None]
        med = float(np.median(v)) if len(v) else None
        if med is not None:
            medians.append((lvl, med))
        out[f"{lvl:g}"] = {
            "expected": lvl,
            "n": int(len(v)),
            "median": _rounded(med),
            "iqr": [_rounded(np.quantile(v, 0.25)), _rounded(np.quantile(v, 0.75))] if len(v) else None,
            "median_abs_deviation_from_expected": _rounded(np.median(np.abs(v - lvl))) if len(v) else None,
            "replicates": reps,
            "replicate_median_range": [min(rep_meds), max(rep_meds)] if rep_meds else None,
            "replicate_median_sd": _rounded(np.std(rep_meds, ddof=1)) if len(rep_meds) >= MIN_REPLICATES else None,
        }

    def line(points):
        if len({x for x, _ in points}) < 2:
            return None
        x, y = np.array(points, dtype=float).T
        slope, intercept = np.polyfit(x, y, 1)
        return {"slope": _rounded(slope), "intercept": _rounded(intercept), "points": int(len(points))}

    return {"levels": out, "fit_level_medians": line(medians), "fit_replicate_medians": line(rep_points)}


@_quiet
def labelled(df, runs, level_of, replicate_of, reference_channel, ratio_channel):
    """The ratios between two channels of a labelled reagent family within each run, against the
    expected log2 ratio of the run (`level_of`, log2 of `ratio_channel` over
    `reference_channel`).

    - Precursor: log2 of the two channels' quantities of a precursor in one run, where the
      table has both.
    - Residue pair: the median of its precursors' ratios in a run. A ratio is only taken within
      one precursor: the two channels of a residue pair can be measured in different charges,
      so a quotient of channel sums or of rolled-up channels is not a ratio.

    Both are summarised per level by `ratio_levels`. The values of each channel are counted per
    run (`values_per_channel`). A table with a `log2_ratio` column (an andes feature table) says
    which ratios over its first channel the tool reported. With `reference_channel` 1, a pair
    whose `ratio_channel` row has none although both quantities are positive (and, with a
    `channel_status` column, both channels are `identified`) is a ratio the tool withheld: it is
    not scored and is counted in `ratios_withheld`. A null `log2_ratio` where a channel is not
    identified only says that the tool took no ratio there, and the pair is scored."""
    if CHANNEL not in df.columns or (len(df) and not df[CHANNEL].notna().any()):
        raise ValueError("a labelled design needs a table with a `channel` column")
    ch = pd.to_numeric(df[CHANNEL], errors="coerce")
    ref, other = df[ch == reference_channel], df[ch == ratio_channel]
    keys = ["precursor", "run"]
    reported = LOG2_RATIO in df.columns and reference_channel == LOG2_RATIO_BASE_CHANNEL
    status = [CHANNEL_STATUS] if reported and CHANNEL_STATUS in df.columns else []
    ratio_side = other[keys + ["quantity"] + status + ([LOG2_RATIO] if reported else [])]
    both = ref[keys + ["quantity"] + status].merge(ratio_side, on=keys, suffixes=("_ref", "_ratio"))
    withheld = pd.Series(False, index=both.index)
    if reported:
        withheld = (both[LOG2_RATIO].isna() & (both["quantity_ref"].astype(float) > 0)
                    & (both["quantity_ratio"].astype(float) > 0))
        for side in ("_ref", "_ratio") if status else ():
            withheld &= both[CHANNEL_STATUS + side] == CHANNEL_IDENTIFIED
    both = both[~withheld]
    precursor = both.assign(log2_ratio=np.log2(both["quantity_ratio"].astype(float) / both["quantity_ref"].astype(float)))
    precursor = precursor.merge(ref[keys + ["residue_pair"]], on=keys)
    rp = precursor.groupby(["residue_pair", "run"], as_index=False)["log2_ratio"].median()
    counts = {str(c): {r: int(n) for r, n in df[ch == c].groupby("run").size().reindex(runs, fill_value=0).items()}
              for c in (reference_channel, ratio_channel)}
    return {
        "reference_channel": reference_channel,
        "ratio_channel": ratio_channel,
        "values_per_channel": counts,
        "ratios_withheld": int(withheld.sum()),
        "precursor": dict(ratio_levels(precursor, level_of, replicate_of),
                          precursors=int(precursor["precursor"].nunique()), values=int(len(precursor))),
        "residue_pair": dict(ratio_levels(rp, level_of, replicate_of),
                             residue_pairs=int(rp["residue_pair"].nunique()), values=int(len(rp))),
    }
