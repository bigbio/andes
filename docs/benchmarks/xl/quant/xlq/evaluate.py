"""Score cross-link quantification tables on one dataset of datasets.json.

    python3 -m xlq.evaluate --dataset hsa_dilution --data $XLBENCH_DATA \\
        --arm skyline_published:skyline:ref/HSA_BS3_DDA_dilution.sky \\
        --arm andes:table:/path/to/xl_quant.tsv --out results/hsa_dilution.json

An arm is NAME:KIND:PATH. KIND `table` is the long table of xlq/table.py (TSV or Parquet), read as
the tool's site-specific quantities: when the table has an `accepted` column, only its accepted
rows are scored, and when it has a `site_resolved` column, only its site-resolved rows. Two
diagnostic kinds read more, and neither is a result of the tool at the residue-pair level:
`table-any-site` keeps the accepted rows whose link sites are not resolved, under the residue
pair they name as representative, and `table-attempts` keeps every row with a value, also the
features the tool measured and rejected. KIND `skyline` is a Skyline document with pseudo-peptide
cross-links, read with the modification names of the dataset's `published.skyline_document`
entry; as for `table`, only its site-resolved values are scored, which leaves out the values of
link-site isomers whose peaks overlap in a run (xlq/skyline.py). The diagnostic kind
`skyline-any-site` keeps them under their own residue pairs. KIND `pdresult` is a directory of
Proteome Discoverer results with MS Annika and apQuant, one `.pdResult` per run
(xlq/pdresult.py). A relative PATH is taken under --data. Every
arm is scored on its own residue pairs and, with more than one arm, also on the residue pairs every
arm quantifies (`common`). The `own` scores of an arm depend on that arm alone: adding or removing
another arm does not change them. Only the choice of the `common` residue pairs looks across arms.
There, keys that differ only in the protein positions listed for a peptide are matched by
`keys.comparison_ids`; the keys themselves are never changed, so the truth of an arm reads the
positions and proteins that arm reported. The result says how many sets of keys were matched and
how many were ambiguous.

A `labelled` design (a reagent family such as BS3-d0/d4 mixed at known ratios in each run) scores
the ratio of two channels within each run against the run's expected log2 ratio (`level`), at
precursor and residue-pair level; its table has one row per precursor, run and channel.

An arm that keeps no row (its run names do not match the design, or a filter removes everything)
is an error. Runs of the table that the design does not have, and runs of the design without a row
in an arm, are named on stderr and in the result.

KIND takes row filters after `?`, joined by `&`: `evidence=identified` keeps the identified rows
(the arm without transfers); `min_COL=X` and `max_COL=X` keep the rows whose column COL is at least
or at most X. An identified row without a value in COL passes, so `max_quant_q=0.01` keeps the
identifications, which carry no quant_q. A transferred row without a value does not: a transfer
without a q-value lost to its decoy. `transferred_min_COL=X` and `transferred_max_COL=X` apply
the same test to the transferred rows only and keep every identified row, which is how a tool's
transfers are swept from complete to strict. Example: `skyline?min_isotope_dotp=0.9`.
"""
import argparse
import hashlib
import json
import sys
import warnings
from pathlib import Path

import pandas as pd

from . import design, keys, metrics, pdresult, skyline, table
from .keys import read_fasta


def sha256(path):
    """SHA-256 of a file; of a directory, over the names and hashes of its files in name order."""
    h = hashlib.sha256()
    if Path(path).is_dir():
        for f in sorted(p for p in Path(path).iterdir() if p.is_file()):
            h.update(f"{f.name} {sha256(f)}\n".encode())
        return h.hexdigest()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path, result):
    """Write a result file. NaN is refused: it is not JSON, and a metric without a value is null."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    print(f"wrote {path}", file=sys.stderr)


def parse_kind(kind):
    """`skyline?min_isotope_dotp=0.9&evidence=identified` -> ('skyline', {filters})."""
    base, _, opts = kind.partition("?")
    filters = {}
    for opt in filter(None, opts.split("&")):
        key, sep, value = opt.partition("=")
        if not sep:
            raise ValueError(f"filter {opt!r} needs KEY=VALUE")
        filters[key] = value
    return base, filters


def apply_filters(df, filters):
    for key, value in filters.items():
        if key == "evidence":
            if value not in table.EVIDENCE:
                raise ValueError(f"filter evidence={value}: not one of {', '.join(table.EVIDENCE)}")
            df = df[df["evidence"] == value]
        elif key[:4] in ("min_", "max_") or key.startswith(("transferred_min_", "transferred_max_")):
            scoped = key.startswith("transferred_")
            test = key.removeprefix("transferred_")
            col = test[4:]
            if col not in df.columns:
                raise ValueError(f"filter {key}: the table has no column {col!r}")
            x = pd.to_numeric(df[col], errors="coerce")
            ok = x >= float(value) if test.startswith("min_") else x <= float(value)
            spared = df["evidence"] == "identified"
            df = df[ok | (spared if scoped else (x.isna() & spared))]
        else:
            raise ValueError(f"unknown filter {key!r} (evidence, min_COL, max_COL, "
                             "transferred_min_COL, transferred_max_COL)")
    return df


def read_arm(kind, path, dataset, data_dir):
    base, filters = parse_kind(kind)
    if base in ("table", "table-any-site", "table-attempts"):
        df, counts = table.read(path, attempts=base == "table-attempts", any_site=base == "table-any-site")
    elif base == "pdresult":
        df, counts = pdresult.read_results(path, read_fasta(Path(data_dir) / dataset["fasta"]["file"]))
    elif base in ("skyline", "skyline-any-site"):
        doc = dataset.get("published", {}).get("skyline_document")
        if doc is None:
            raise ValueError(f"dataset {dataset['name']} has no published.skyline_document entry, "
                             "which names the modifications of a Skyline arm")
        proteins = read_fasta(Path(data_dir) / dataset["fasta"]["file"])
        df, counts = skyline.read_document(path, proteins, doc["spacer_mod"], doc["site_mod"])
        df = table.drop_unresolved(df, counts, base == "skyline-any-site", str(path))
    else:
        raise ValueError(f"unknown arm kind {base!r} (table, table-any-site, table-attempts, skyline, "
                         "skyline-any-site, pdresult)")
    kept = apply_filters(df, filters)
    if filters:
        counts = dict(counts, rows_before_filters=int(len(df)), rows_after_filters=int(len(kept)))
    return kept, counts


def score(df, dataset, data_dir, rollup, keep=None, candidates=False):
    """All metrics the dataset's design supports, for one arm's table.

    In an absence design, the transfers of an arm of reported values (`table`) are counted as
    reported, at the threshold of the run that made them: acceptance and the claims of one peak
    by two elution groups depend on that threshold, so the arm says nothing about any other one.
    The q-value limits are applied only to `table-attempts` (`candidates`): every transfer the
    tool scored, before acceptance and claims, which calibrates the q-value itself, not the
    reported values. Where the runs carry an `identity_truth` (what any run of the design may
    hold), `identities` counts the transfers that it does not hold either: wrong
    identifications, apart from the peaks placed in a run that lacks a real cross-link."""
    runs = [r["run"] for r in dataset["runs"]]
    if keep is not None:
        df = df[df["residue_pair"].isin(keep)]
    M = metrics.log_matrix(df, runs, rollup)
    P = metrics.precursor_matrix(df, runs)
    if dataset.get("normalise", False):
        shift = metrics.run_shifts(M, runs)
        M, P = M - shift, P - shift
    out = {"depth": metrics.depth(df, M)}
    if dataset["design"] == "dilution":
        level_of = {r["run"]: r["level"] for r in dataset["runs"]}
        injections = dataset.get("injections_per_level", metrics.MIN_REPLICATES)
        out["dilution"] = metrics.dilution(M, level_of, dataset["reference_level"], injections)
        out["dilution_against"] = {f"{lvl:g}": metrics.dilution(M, level_of, lvl, injections)
                                   for lvl in dataset.get("other_reference_levels", [])}
        groups = {f"{lvl:g}": [r for r in runs if level_of[r] == lvl] for lvl in sorted(set(level_of.values()))}
        groups = {lvl: rs for lvl, rs in groups.items() if len(rs) >= metrics.MIN_REPLICATES}
        if groups:
            out["precision"] = metrics.precision(M, groups)
            out["precision_precursor"] = metrics.precision(P, groups)
            out["run_offsets"] = metrics.run_offsets(P, groups)
        out["identified_per_run"] = metrics.identified_per_run(df, runs)
        out["values_per_run"] = metrics.values_per_run(df, runs)
        out["missing_by_level"] = metrics.missing_by_level(M, level_of)
        if any(r.get("truth") for r in dataset["runs"]):
            out["identities"] = metrics.transfers(df, design.absence(dataset, data_dir))
    elif dataset["design"] == "replicates":
        groups = {}
        for r in dataset["runs"]:
            groups.setdefault(r["group"], []).append(r["run"])
        out["precision"] = metrics.precision(M, groups)
        out["precision_precursor"] = metrics.precision(P, groups)
        out["run_offsets"] = metrics.run_offsets(P, groups)
        centred = metrics.centre_runs(P, out["run_offsets"])
        out["precision_precursor_centred"] = metrics.precision(centred, groups)
        out["identified_per_run"] = metrics.identified_per_run(df, runs)
        out["null_calls"] = metrics.null_calls(M, groups)
    elif dataset["design"] == "labelled":
        level_of = {r["run"]: r["level"] for r in dataset["runs"]}
        replicate_of = {r["run"]: r.get("replicate", r["run"]) for r in dataset["runs"]}
        out["labelled"] = metrics.labelled(df, runs, level_of, replicate_of,
                                           dataset["reference_channel"], dataset["ratio_channel"])
        out["identified_per_run"] = metrics.identified_per_run(df, runs)
    elif dataset["design"] == "absence":
        levels = metrics.ABSENCE_Q_LEVELS if candidates else ()
        view = "candidates before acceptance and peak claims" if candidates else "reported values"
        out["transfers"] = dict(metrics.transfers(df, design.absence(dataset, data_dir), levels), view=view)
        if any(r.get("identity_truth") for r in dataset["runs"]):
            out["identities"] = dict(metrics.transfers(
                df, design.absence(dataset, data_dir, key="identity_truth"), levels), view=view)
    return out


def contrast(first, second, ids, dataset, rollup):
    """Per dilution step, the paired contrast (`metrics.paired_contrast`) of two arms' step
    errors on the residue pairs both have, matched by `keys.comparison_ids`; each arm's residue
    pairs are rolled up from its own values. With `normalise`, each arm's runs are shifted as for
    its scores."""
    runs = [r["run"] for r in dataset["runs"]]
    level_of = {r["run"]: r["level"] for r in dataset["runs"]}
    injections = dataset.get("injections_per_level", metrics.MIN_REPLICATES)
    errors = []
    for df in (first, second):
        M = metrics.log_matrix(df, runs, rollup)
        if dataset.get("normalise", False):
            M = M - metrics.run_shifts(M, runs)
        errors.append({step: e.rename(index=ids) for step, e in metrics.step_errors(M, level_of, injections).items()})
    return {step: metrics.paired_contrast(errors[0][step], errors[1][step]) for step in errors[0]}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--data", required=True, help="the benchmark data directory ($XLBENCH_DATA)")
    ap.add_argument("--arm", action="append", required=True, help="NAME:KIND:PATH")
    ap.add_argument("--rollup", default="median-polish", choices=["median-polish", "sum"])
    ap.add_argument("--manifest", default=str(design.HERE / "datasets.json"))
    ap.add_argument("--same-peak", action="append", default=[], metavar="A,B",
                    help="the dilution steps of arms A and B on the values both measure at one peak")
    ap.add_argument("--contrast", action="append", default=[], metavar="A,B",
                    help="per dilution step, A minus B in median error and spread on the residue pairs "
                         "both arms have, with paired bootstrap intervals")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    dataset = design.load(a.dataset, a.manifest)
    design_runs = [r["run"] for r in dataset["runs"]]
    tables, result = {}, {"dataset": a.dataset, "design": dataset["design"], "rollup": a.rollup, "arms": {}}
    for spec in a.arm:
        if spec.count(":") < 2:
            sys.exit(f"--arm {spec}: expected NAME:KIND:PATH")
        name, kind, path = spec.split(":", 2)
        path = Path(path) if Path(path).is_absolute() else Path(a.data) / path
        try:
            df, counts = read_arm(kind, path, dataset, a.data)
            read_rows = len(df)
            df, dropped = design.match_runs(df, dataset)
        except ValueError as e:
            sys.exit(f"arm {name}: {e}")
        if df.empty:
            why = (f"none of its runs is a run of {a.dataset} (e.g. {dropped[0]!r} against {design_runs[0]!r})"
                   if read_rows else "its filters keep no row")
            sys.exit(f"arm {name}: no row to score, {why}")
        missing = [r for r in design_runs if r not in set(df["run"])]
        if dropped:
            print(f"arm {name}: {len(dropped)} run(s) of the table are not in the design and were "
                  f"dropped, e.g. {dropped[0]!r}", file=sys.stderr)
        if missing:
            print(f"arm {name}: no row for {len(missing)} of the {len(design_runs)} runs of the "
                  f"design, e.g. {missing[0]!r}", file=sys.stderr)
        tables[name] = df
        result["arms"][name] = {"kind": kind, "file": path.name, "sha256": sha256(path),
                                "read": counts, "runs_dropped": dropped, "runs_without_rows": missing}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        try:
            for name, df in tables.items():
                candidates = parse_kind(result["arms"][name]["kind"])[0] == "table-attempts"
                result["arms"][name]["own"] = score(df, dataset, a.data, a.rollup, candidates=candidates)
            if len(tables) > 1:
                arm_keys = {name: set(df["residue_pair"]) for name, df in tables.items()}
                ids, report = keys.comparison_ids(arm_keys)
                result["key_matching"] = report
                if report["ambiguous_sets"]:
                    print(f"{report['ambiguous_sets']} set(s) of residue-pair keys overlap between arms "
                          "but do not match one to one; they are not treated as shared", file=sys.stderr)
                common = set.intersection(*({ids[k] for k in arm} for arm in arm_keys.values()))
                result["common_residue_pairs"] = len(common)
                if not common:
                    print("the arms share no residue pair: the `common` view is empty", file=sys.stderr)
                for name, df in tables.items():
                    keep = {k for k in arm_keys[name] if ids[k] in common}
                    candidates = parse_kind(result["arms"][name]["kind"])[0] == "table-attempts"
                    result["arms"][name]["common"] = score(df, dataset, a.data, a.rollup, keep=keep,
                                                           candidates=candidates)
            for spec in a.contrast:
                first, _, second = spec.partition(",")
                if first not in tables or second not in tables or len(tables) < 2:
                    sys.exit(f"--contrast {spec}: expected two arm names of this call")
                result.setdefault("contrast", {})[f"{first},{second}"] = contrast(
                    tables[first], tables[second], ids, dataset, a.rollup)
            for spec in a.same_peak:
                first, _, second = spec.partition(",")
                if first not in tables or second not in tables:
                    sys.exit(f"--same-peak {spec}: expected two arm names of this call")
                level_of = {r["run"]: r["level"] for r in dataset["runs"]}
                injections = dataset.get("injections_per_level", metrics.MIN_REPLICATES)
                pair = metrics.same_peak_steps(tables[first], tables[second], level_of, injections)
                pair["against"] = {f"{ref:g}": metrics.same_peak_against(
                    tables[first], tables[second], level_of, ref, injections)
                    for ref in dataset.get("other_reference_levels", [])}
                result.setdefault("same_peak", {})[f"{first},{second}"] = pair
        except ValueError as e:
            sys.exit(f"{a.dataset}: {e}")
    write_json(a.out, result)


if __name__ == "__main__":
    main()
