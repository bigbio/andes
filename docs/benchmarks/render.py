#!/usr/bin/env python3
"""Render the headline benchmark tables from docs/benchmarks/results/*.json.

Each table is stored once, in results/. This script writes it into every page that shows it,
between the markers `<!-- BEGIN generated: <id> -->` and `<!-- END generated: <id> -->`, and
writes website/benchmarks.json, the input of the site figures. With --check it writes nothing
and exits non-zero when any copy differs from what the JSON gives.
"""
import argparse
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RESULTS = HERE / "results"
SITE_JSON = ROOT / "website" / "benchmarks.json"
PAGES = [ROOT / "README.md", ROOT / "website" / "pages" / "quantification.md", *sorted(HERE.glob("*.md")),
         HERE / "xl" / "README.md", HERE / "xl" / "quant" / "README.md"]
BLOCK = re.compile(
    r"(<!-- BEGIN generated: (?P<id>[\w-]+) \(docs/benchmarks/render\.py\) -->\n)"
    r"(?P<body>.*?)"
    r"(<!-- END generated: (?P=id) -->)",
    re.S,
)


def load():
    return {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted(RESULTS.glob("*.json"))}


def fmt(v, spec=""):
    if v is None:
        return "—"
    if isinstance(v, list):
        return "–".join(fmt(x, spec) for x in v)
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, int):
        return f"{v:,}"
    if isinstance(v, float):
        return format(v, spec) if spec else f"{v:g}"
    return str(v)


def lookup(obj, path):
    for key in path.split("."):
        if isinstance(obj, list):
            obj = next(x for x in obj if x.get("id") == key)
        elif "tools" in obj and key in {t["id"] for t in obj["tools"]}:
            obj = next(t for t in obj["tools"] if t["id"] == key)["values"]
        elif "modules" in obj and key in obj["modules"]:
            obj = obj["modules"][key]["rows"]
        else:
            obj = obj[key]
    return obj


def resolve(text, data):
    sources = {"engines": data["identification"]["engines"], "pb": data["proteobench"]}

    def repl(m):
        src, path, spec = m.group(1), m.group(2), m.group(3) or ""
        return fmt(lookup(sources[src], path), spec.lstrip("|"))

    return re.sub(r"\{\{(\w+):([^|}]+)(\|[^}]+)?\}\}", repl, text)


def table(header, align, rows):
    sep = ["---:" if a == "right" else "---" for a in align]
    def line(cells):
        return "|" + "".join(f" {c} |" if c else " |" for c in cells)

    lines = [line(header), "|" + "|".join(sep) + "|"] + [line(r) for r in rows]
    return "\n".join(lines) + "\n"


VERDICTS = {
    "🟢": ("well ahead", "ahead", "on target"),
    "🟡": ("on par", "near nominal"),
    "🔴": ("well behind", "behind", "above nominal"),
    "⚪": ("not compared", "not tested"),
}


def check_verdict(cell, where):
    marks = re.findall(r"(🟢|🟡|🔴|⚪) ([a-z]+(?: [a-z]+)?)", cell)
    if not marks or len(marks) != len(re.findall("🟢|🟡|🔴|⚪", cell)):
        raise SystemExit(f"{where}: verdict '{cell}' needs an icon followed by a verdict word")
    for icon, words in marks:
        if not any(words == w or words.startswith(w + " ") for w in VERDICTS[icon]):
            raise SystemExit(f"{where}: '{icon} {words}' is not one of {', '.join(VERDICTS[icon])}")


def summary(data, name):
    s = data[name]["summary"]
    for i, r in enumerate(s["rows"]):
        check_verdict(r[s["verdict_column"]], f"results/{name}.json row {i + 1}")
    return table(s["header"], s["align"], [[resolve(c, data) for c in r] for r in s["rows"]])


def tool_cell(tool, ds, key, unit="", spec=""):
    v = tool["values"].get(ds["id"], {}).get(key)
    if v is None:
        return "—"
    row = tool["values"][ds["id"]]
    build = row.get("build", tool.get("build"))
    if key != "psms":
        build = row.get("cost_build", tool.get("cost_build", build))
    mark = " ‡" if build != tool.get("build") else ""
    one = "¹" if tool.get("single_run") and not isinstance(v, list) else ""
    return f"{fmt(v, spec)}{unit}{one}{mark}"


def engines_psms(data):
    e = data["identification"]["engines"]
    header = ["Engine"] + [d["long"] for d in e["datasets"] if d["id"] != "phospho"]
    sets = [d for d in e["datasets"] if d["id"] != "phospho"]
    rows = []
    for t in e["tools"]:
        label = t["name"]
        if t.get("build"):
            label = f"{t['name']} `{t['build']}` ({t['date']})"
        elif t.get("date"):
            label = f"{t['name']} ({t['date']})"
        else:
            label = f"{t['name']} †"
        rows.append([label] + [tool_cell(t, d, "psms") for d in sets])
    for t in e["tools"]:
        if any("wall" in t["values"].get(d["id"], {}) for d in sets):
            rows.append([f"*{t['name'].split()[0]} wall time*"] + [f"*{tool_cell(t, d, 'wall', ' s')}*" for d in sets])
    return table(header, ["left"] + ["right"] * len(sets), rows)


def engines_cost(data):
    e = data["identification"]["engines"]
    rows = []
    for d in e["datasets"]:
        first = True
        for t in e["tools"]:
            if "wall" not in t["values"].get(d["id"], {}):
                continue
            rows.append([
                d["name"] if first else "",
                t["name"],
                tool_cell(t, d, "psms"),
                tool_cell(t, d, "wall", " s"),
                tool_cell(t, d, "cpu", " s"),
                tool_cell(t, d, "mem", " GB", ".1f"),
            ])
            first = False
    header = ["dataset", "engine", "PSMs @ q≤0.01", "wall", "CPU time", "peak memory"]
    return table(header, ["left", "left", "right", "right", "right", "right"], rows)


def opt_in(data):
    rows = []
    for r in data["opt_in"]["rows"]:
        cells = [r["mode"]]
        for side in ("andes", "without"):
            v = r[side]
            cells.append(v if isinstance(v, str) else f"{fmt(v['psms'])} / {fmt(v['peptides'])}")
        rows.append(cells)
    return table(["mode", "andes", "without the mode"], ["left", "left", "left"], rows)


def leaderboard(data, module):
    rows = [[r["submission"], r["mbr"], fmt(r["precursors"]), fmt(r["eps"], ".3f"), fmt(r["ecoli_eps"], ".3f"),
             fmt(r["cv"], ".3f"), r["transfer_control"]] for r in data["proteobench"]["modules"][module]["rows"]]
    header = ["tool (submission)", "MBR", "precursors", "median \\|ε\\|", "E. coli \\|ε\\|", "CV", "transfer control"]
    return table(header, ["left", "left", "right", "right", "right", "right", "left"], rows)


def proteobench_plotted(data):
    rows = []
    for module, m in data["proteobench"]["modules"].items():
        first = True
        for r in m["rows"]:
            if "plot" not in r:
                continue
            name = f"**{r['plot']}**" if r.get("andes") else r["plot"]
            rows.append([f"{module} ({m['dataset']})" if first else "", name, fmt(r["precursors"]),
                         fmt(r["eps"], ".3f"), fmt(r["cv"], ".3f")])
            first = False
    header = ["module", "submission", "precursors in ≥ 3 runs", "median \\|ε\\|", "CV"]
    return table(header, ["left", "left", "right", "right", "right"], rows)


XLQ_ARMS = {
    "skyline_any_site": "every peak (as published)",
    "skyline": "every peak with resolved sites",
    "skyline_idotp0.7": "isotope dot product ≥ 0.7",
    "skyline_idotp0.9": "isotope dot product ≥ 0.9",
    "skyline_idotp0.95": "isotope dot product ≥ 0.95",
    "skyline_identified": "identified peaks only",
}

XLQ_ANDES_ARMS = {
    "skyline": "Skyline, every peak with resolved sites",
    "skyline_idotp0.8": "Skyline, isotope dot product ≥ 0.8",
    "skyline_idotp0.9": "Skyline, isotope dot product ≥ 0.9",
    "skyline_identified": "Skyline, identified peaks only",
    "andes": "andes, site-resolved elution groups",
    "andes_identified": "andes, the same without transfers",
    "andes_any_site": "andes, every elution group (diagnostic)",
    "andes_loq": "andes, above the quantification limit",
    "andes_detected": "andes, transfers the run detects",
}


def percent(v, decimals=0):
    return "—" if v is None else f"{100 * v:.{decimals}f} %"


def xlq_dilution(data):
    """Cross-link quantification, HSA dilution: one row per arm of results/xl_quant_hsa_dilution.json."""
    rows, levels, top = [], [], ""
    for arm, a in data["xl_quant_hsa_dilution"]["arms"].items():
        own = a["own"]
        depth, dil = own["depth"], own["dilution"]
        levels, top = list(dil["levels"]), f"{dil['reference_level']:g}"
        low = dil["levels"][levels[0]]
        rows.append([
            XLQ_ARMS.get(arm, f"`{arm}`"), fmt(depth["residue_pairs"]), fmt(depth["rows"]),
            percent(depth["rows_transferred"] / depth["rows"]), fmt(dil["residue_pairs_at_every_level"]),
            fmt(dil["slope"], ".2f"), *[fmt(dil["levels"][k]["median_error"], "+.2f") for k in levels],
            percent(own["precision"][top]["median_cv_2plus"]),
            f"{low['de_called_expected_sign']} of {low['de_tested']}",
        ])
    header = ["Skyline values", "residue pairs", "values", "without identification", "at every level", "slope",
              *[f"error {k}×" for k in levels], f"CV at {top}×", f"changed at {levels[0]}×"]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_andes_dilution(data, view):
    """andes next to the published Skyline values on the HSA dilution: one row per arm of
    results/xl_quant_hsa_dilution_andes.json, on its own residue pairs or on the common ones."""
    rows, levels, top = [], [], ""
    for arm, a in data["xl_quant_hsa_dilution_andes"]["arms"].items():
        scored = a[view]
        depth, dil = scored["depth"], scored["dilution"]
        levels, top = list(dil["levels"]), f"{dil['reference_level']:g}"
        low = dil["levels"][levels[0]]
        rows.append([
            XLQ_ANDES_ARMS.get(arm, f"`{arm}`"), fmt(depth["residue_pairs"]), fmt(depth["rows"]),
            percent(depth["rows_transferred"] / depth["rows"]), fmt(dil["residue_pairs_at_every_level"]),
            fmt(dil["slope"], ".2f"), *[fmt(dil["levels"][k]["median_abs_error"], ".2f") for k in levels],
            percent(low["within_2x"]),
            percent(scored["precision"][levels[0]]["median_cv_2plus"]),
            percent(scored["precision"][top]["median_cv_2plus"]),
            f"{low['de_called_expected_sign']} of {low['de_tested']}",
        ])
    header = ["values", "residue pairs", "values", "without identification", "at every level", "slope",
              *[f"abs. error {k}×" for k in levels], f"within 2× at {levels[0]}×", f"CV at {levels[0]}×",
              f"CV at {top}×", f"changed at {levels[0]}×"]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_step_cell(v):
    """A step error with its 95 % bootstrap interval and the residue pairs behind it."""
    ci = v.get("median_error_ci95")
    interval = f" [{fmt(ci[0], '+.2f')}, {fmt(ci[1], '+.2f')}]" if ci else ""
    return f"{fmt(v['median_error'], '+.2f')}{interval} ({v['n']})"


def xlq_andes_steps(data):
    """The error of the log2 ratio between neighbouring levels, each arm on its own residue pairs."""
    arms = data["xl_quant_hsa_dilution_andes"]["arms"]
    rows, steps = [], {}
    for arm in ("skyline", "skyline_idotp0.8", "skyline_idotp0.9", "andes", "andes_identified", "andes_detected",
                "andes_loq"):
        if arm not in arms:
            continue
        steps = arms[arm]["own"]["dilution"]["steps"]
        rows.append([XLQ_ANDES_ARMS[arm], *[xlq_step_cell(v) for v in steps.values()]])
    header = ["values", *[f"{k.replace('>', '× to ')}× (expected {fmt(v['expected_log2'], '+.2f')})"
                          for k, v in steps.items()]]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_spread_cell(v):
    """The spread of a step's errors with its 95 % bootstrap interval."""
    ci = v.get("spread_ci95")
    interval = f" [{fmt(ci[0], '.2f')}, {fmt(ci[1], '.2f')}]" if ci else ""
    return f"{fmt(v.get('spread'), '.2f')}{interval}"


def xlq_andes_spread(data):
    """The spread of the residue pairs' step ratios around their median, each arm on its own
    residue pairs: an error that needs no truth about how much of each level was delivered."""
    arms = data["xl_quant_hsa_dilution_andes"]["arms"]
    rows, steps = [], {}
    for arm in ("skyline", "skyline_idotp0.8", "skyline_idotp0.9", "andes", "andes_identified", "andes_detected",
                "andes_loq"):
        if arm not in arms:
            continue
        steps = arms[arm]["own"]["dilution"]["steps"]
        rows.append([XLQ_ANDES_ARMS[arm], *[xlq_spread_cell(v) for v in steps.values()]])
    header = ["values", *[f"{k.replace('>', '× to ')}×" for k in steps]]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_contrast_cell(c, what):
    """A paired difference (`median_error` or `spread`) with its 95 % bootstrap interval."""
    v, ci = c.get(f"{what}_difference"), c.get(f"{what}_difference_ci95")
    if v is None:
        return "—"
    return f"{fmt(v, '+.2f')} [{fmt(ci[0], '+.2f')}, {fmt(ci[1], '+.2f')}]"


def xlq_contrasts(result, pairs, step_label):
    """Per step, A minus B in median step error and in spread on the residue pairs both arms
    have, with paired bootstrap intervals, for each pair of arms of `pairs` (key -> label)."""
    contrasts = result.get("contrast", {})
    pairs = {k: v for k, v in pairs.items() if k in contrasts}
    steps = next(iter(contrasts[k] for k in pairs)) if pairs else {}
    rows = []
    for step in steps:
        row = [step_label(step)]
        for key in pairs:
            c = contrasts[key][step]
            row += [fmt(c["n"]), xlq_contrast_cell(c, "median_error"), xlq_contrast_cell(c, "spread")]
        rows.append(row)
    header = ["step"]
    for label in pairs.values():
        header += [f"{label}: residue pairs", "difference of the median step", "difference of the spread"]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_hsa_contrasts(data):
    """andes minus Skyline's filtered views on the residue pairs both have."""
    return xlq_contrasts(data["xl_quant_hsa_dilution_andes"],
                         {"andes,skyline_idotp0.8": "andes − Skyline ≥ 0.8",
                          "andes,skyline_idotp0.9": "andes − Skyline ≥ 0.9"},
                         lambda step: f"{step.replace('>', '× to ')}×")


def xlq_loading_contrasts(data):
    """andes minus the published MS Annika + apQuant values on the residue pairs both have."""
    def label(step):
        low, high = step.split(">")
        return f"{float(low) * 800:g} to {float(high) * 800:g} ng"
    return xlq_contrasts(data["xl_quant_loading_matzinger_andes"],
                         {"andes,ms_annika_apquant": "andes − MS Annika + apQuant"}, label)


XLQ_LOADING_ARMS = {
    "ms_annika_apquant": "MS Annika + apQuant (published, each run on its own)",
    "andes": "andes, site-resolved elution groups",
    "andes_identified": "andes, the same without transfers",
    "andes_detected": "andes, transfers the run detects",
}


def xlq_loading_steps(data):
    """andes on the Matzinger loading series: per step between neighbouring loads, the error of
    the step of the MS1 signal against the nominal one, and for each andes view the error of the
    median step and the spread of the residue pairs' steps around it."""
    arms = data["xl_quant_loading_matzinger_andes"]["arms"]
    signal = data["xl_quant_loading_matzinger_signal"]
    manifest = json.loads((HERE / "xl" / "quant" / "datasets.json").read_text(encoding="utf-8"))
    run_of = {f"{r['level']:g}": r["run"] for d in manifest if d["name"] == "loading_matzinger" for r in d["runs"]}
    views = [a for a in XLQ_LOADING_ARMS if a in arms]
    rows = []
    for step, first in arms[views[0]]["own"]["dilution"]["steps"].items():
        low, high = step.split(">")
        sig = signal["log2_against_reference"]
        a_sig, b_sig = sig[run_of[low]], sig[run_of[high]]
        signal_error = None if a_sig is None or b_sig is None else b_sig - a_sig - first["expected_log2"]
        row = [f"{float(low) * 800:g} to {float(high) * 800:g} ng", fmt(first["expected_log2"], "+.2f"),
               fmt(signal_error, "+.2f")]
        for arm in views:
            v = arms[arm]["own"]["dilution"]["steps"][step]
            row += [xlq_step_cell(v), xlq_spread_cell(v)] if v["n"] else ["—", "—"]
        rows.append(row)
    header = ["step", "nominal log2 ratio", "MS1 signal: error of the step"]
    for arm in views:
        header += [f"{XLQ_LOADING_ARMS[arm]}: error of the median step", "spread"]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_loading_runs(data):
    """Per run of the loading series: its MS1 signal and its identified values, which no
    quantity enters, next to its nominal load, and the values andes reports in it."""
    arms = data["xl_quant_loading_matzinger_andes"]["arms"]
    manifest = json.loads((HERE / "xl" / "quant" / "datasets.json").read_text(encoding="utf-8"))
    runs = [r for d in manifest if d["name"] == "loading_matzinger" for r in d["runs"]]
    identified = arms["andes"]["own"]["identified_per_run"]
    values = arms["andes"]["own"]["values_per_run"]
    published = arms["ms_annika_apquant"]["own"]["values_per_run"]
    signal = data["xl_quant_loading_matzinger_signal"]
    rows = [[f"{r['loaded_ng']:g} ng", fmt(signal["nominal_log2"][r["run"]], "+.2f"),
             fmt(signal["log2_against_reference"][r["run"]], "+.2f"), fmt(published[r["run"]]),
             fmt(identified[r["run"]]), fmt(values[r["run"]])] for r in runs]
    header = ["load", "nominal log2 against 800 ng", "MS1 signal, log2 against 800 ng",
              "MS Annika + apQuant: values", "andes: identified values", "andes: values with transfers"]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_loading_identities(data):
    """Values of cross-links outside the synthetic library, by evidence."""
    arms = data["xl_quant_loading_matzinger_andes"]["arms"]
    rows = []
    for arm, label in (("ms_annika_apquant", "MS Annika + apQuant (published)"),
                       ("andes", "andes, site-resolved elution groups"),
                       ("andes_any_site", "andes, every elution group")):
        if arm not in arms:
            continue
        t = arms[arm]["own"]["identities"]
        rows.append([label, fmt(t["identified"]), fmt(t["identified_absent"]),
                     percent(t["identified_absent"] / t["identified"], 1) if t["identified"] else "—",
                     fmt(t["transferred"]), fmt(t["false_transfers"]), percent(t["false_transfer_rate"], 1)])
    header = ["values", "identified", "outside the library", "share", "transferred", "outside the library",
              "share"]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_loading_same_peak(data):
    """The steps of andes and of the published MS Annika + apQuant values on the peaks both
    measure in the loading series."""
    pair = data["xl_quant_loading_matzinger_andes"]["same_peak"]["andes,ms_annika_apquant"]
    rows = []
    for step, v in pair["steps"].items():
        if not v["a"]["n"]:
            continue
        low, high = step.split(">")
        c = v.get("contrast", {})
        rows.append([f"{float(low) * 800:g} to {float(high) * 800:g} ng ({fmt(v['expected_log2'], '+.2f')})",
                     xlq_step_cell(v["a"]), xlq_spread_cell(v["a"]), xlq_step_cell(v["b"]), xlq_spread_cell(v["b"]),
                     xlq_contrast_cell(c, "median_error"), xlq_contrast_cell(c, "spread")])
    header = ["step (nominal)", f"andes ({pair['precursors']} precursors): error of the median step", "spread",
              "MS Annika + apQuant, same peaks: error of the median step", "spread",
              "andes − apQuant: median step (paired)", "spread (paired)"]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_andes_against(data, level):
    """The errors of each arm against another level of the dilution than the manifest's
    reference, on its own residue pairs."""
    rows, levels = [], []
    for arm, a in data["xl_quant_hsa_dilution_andes"]["arms"].items():
        dil = a["own"]["dilution_against"][level]
        levels = list(dil["levels"])
        rows.append([
            XLQ_ANDES_ARMS.get(arm, f"`{arm}`"),
            *[fmt(dil["levels"][k]["median_error"], "+.2f") for k in levels],
            *[fmt(dil["levels"][k]["median_abs_error"], ".2f") for k in levels],
            *[percent(dil["levels"][k]["within_2x"]) for k in levels],
        ])
    header = ["values", *[f"error {k}×" for k in levels],
              *[f"abs. error {k}×" for k in levels], *[f"within 2× at {k}×" for k in levels]]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_curve_label(arm):
    """The row label of an arm of results/xl_quant_hsa_dilution_curve.json."""
    if arm.startswith("skyline_idotp"):
        return f"Skyline, isotope dot product ≥ {arm.removeprefix('skyline_idotp')}"
    if arm.startswith("andes_transfers"):
        return f"andes, transfers at a feature score ≥ {arm.removeprefix('andes_transfers')}"
    if arm.startswith("andes_transfer_q"):
        return f"andes, transfers at a q-value ≤ {arm.removeprefix('andes_transfer_q')}"
    if arm == "andes_detected":
        return "andes, transfers the run detects (`apex_to_threshold` ≥ 1)"
    return "andes, every accepted value" if arm == "andes" else f"`{arm}`"


def xlq_curve(data):
    """Each tool swept from complete to strict, sorted by the residue pairs with a value at every
    level, so that rows of about the same completeness stand next to each other."""
    rows = []
    for arm, a in data["xl_quant_hsa_dilution_curve"]["arms"].items():
        own = a["own"]
        dil, against = own["dilution"], own["dilution_against"]["0.9"]["levels"]
        rows.append((dil["residue_pairs_at_every_level"], [
            xlq_curve_label(arm), fmt(dil["residue_pairs_at_every_level"]),
            *[fmt(v["median_error"], "+.2f") for v in dil["steps"].values()],
            *[fmt(against[k]["median_abs_error"], ".2f") for k in ("0.1", "0.3", "0.5")],
            percent(own["precision"]["0.1"]["median_cv_2plus"]), percent(own["precision"]["1"]["median_cv_2plus"]),
        ]))
    steps = next(iter(data["xl_quant_hsa_dilution_curve"]["arms"].values()))["own"]["dilution"]["steps"]
    header = ["values", "at every level",
              *[f"step {k.replace('>', '× to ')}× (expected {fmt(v['expected_log2'], '+.2f')})" for k, v in steps.items()],
              "abs. error 0.1× against 0.9×", "abs. error 0.3× against 0.9×", "abs. error 0.5× against 0.9×",
              "CV at 0.1×", "CV at 1×"]
    ordered = [r for _, r in sorted(rows, key=lambda x: -x[0])]
    return table(header, ["left"] + ["right"] * (len(header) - 1), ordered)


def xlq_same_peak(data):
    """The dilution steps of andes and of Skyline's values on the peaks both measure."""
    pairs = data["xl_quant_hsa_dilution_andes"].get("same_peak", {})
    labels = {"skyline": "every Skyline value", "skyline_idotp0.9": "Skyline at an isotope dot product ≥ 0.9"}
    rows, header = [], ["step (expected)"]
    for key, label in labels.items():
        if f"andes,{key}" in pairs:
            n = pairs[f"andes,{key}"]["precursors"]
            header += [f"andes, peaks shared with {label} ({n} precursors)", "Skyline on the same peaks",
                       "andes − Skyline (paired)"]
    steps = next(iter(pairs.values()))["steps"] if pairs else {}
    for step, first in steps.items():
        row = [f"{step.replace('>', '× to ')}× ({fmt(first['expected_log2'], '+.2f')})"]
        for key in labels:
            pair = pairs.get(f"andes,{key}")
            if pair:
                v = pair["steps"][step]
                row += [xlq_step_cell(v["a"]), xlq_step_cell(v["b"]),
                        xlq_contrast_cell(v.get("contrast", {}), "median_error")]
        rows.append(row)
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_same_peak_against(data):
    """On the same peaks, the error of each level's step to the 0.9× level, for both tools, and
    their paired difference."""
    pairs = data["xl_quant_hsa_dilution_andes"].get("same_peak", {})
    labels = {"skyline": "every Skyline value", "skyline_idotp0.9": "Skyline at an isotope dot product ≥ 0.9"}
    header, rows = ["level"], {}
    for key, label in labels.items():
        pair = pairs.get(f"andes,{key}", {}).get("against", {}).get("0.9")
        if not pair:
            continue
        header += [f"andes, peaks shared with {label}", "Skyline on the same peaks", "andes − Skyline (paired)"]
        for lvl, v in pair.items():
            rows.setdefault(lvl, [f"{lvl}× to 0.9×" if float(lvl) < 0.9 else f"0.9× to {lvl}×"])
            rows[lvl] += [xlq_step_cell(v["a"]), xlq_step_cell(v["b"]),
                          xlq_contrast_cell(v.get("contrast", {}), "median_error")]
    return table(header, ["left"] + ["right"] * (len(header) - 1), list(rows.values()))


def xlq_missing_by_level(data):
    """Where the values of the HSA residue pairs that lack at most three of the 15 runs are
    missing, per level, next to the residue pairs with a value in every run."""
    arms = data["xl_quant_hsa_dilution_andes"]["arms"]
    names = [("skyline_idotp0.8", "Skyline, isotope dot product ≥ 0.8"),
             ("skyline_idotp0.9", "Skyline, isotope dot product ≥ 0.9"),
             ("andes", "andes, site-resolved elution groups"),
             ("andes_identified", "andes, the same without transfers")]
    levels = list(arms["andes"]["own"]["missing_by_level"]["missing"])
    rows = []
    for name, label in names:
        m = arms[name]["own"]["missing_by_level"]
        rows.append([label, fmt(m["complete"]), fmt(m["residue_pairs"])] + [fmt(m["missing"][lvl]) for lvl in levels])
    header = ["values", "residue pairs in all 15 runs", "missing 1 to 3 runs"] + [f"missing at {lvl}×" for lvl in levels]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_andes_identified(data):
    """The identified values per run of each level, in the published document and in andes: a
    count that does not depend on any quantity."""
    arms = data["xl_quant_hsa_dilution_andes"]["arms"]
    found = data["xl_quant_hsa_dilution_identified"]
    manifest = json.loads((HERE / "xl" / "quant" / "datasets.json").read_text(encoding="utf-8"))
    level_of = {r["run"]: r["level"] for d in manifest if d["name"] == "hsa_dilution" for r in d["runs"]}
    rows = []
    for level in sorted(set(level_of.values())):
        of_level = [r for r, lvl in level_of.items() if lvl == level]
        rows.append([f"{level:g}×",
                     ", ".join(fmt(found["skyline_identified_peaks"][r]) for r in of_level),
                     ", ".join(fmt(found["andes_matches"][r]) for r in of_level),
                     ", ".join(fmt(arms["andes"]["own"]["identified_per_run"][r]) for r in of_level)])
    header = ["level", "Skyline document: identified peaks per run, any area",
              f"andes: cross-link matches per run at {fmt(100 * found['xl_fdr'], '.0f')} %",
              "andes: accepted identified values per run (after measurement)"]
    return table(header, ["left", "right", "right", "right"], rows)


def xlq_andes_depth(data):
    """What andes read from the 15 runs: the counts behind the arms of the andes result."""
    arms = data["xl_quant_hsa_dilution_andes"]["arms"]
    read = arms["andes_any_site"]["read"]
    own = {name: arms[name]["own"]["depth"] for name in ("andes", "andes_identified", "andes_any_site")}
    rows = [
        ["features measured (a charge of an elution group in a run)", fmt(read["rows_with_quantity"])],
        ["of these, rejected by andes and not scored", fmt(read["not_accepted"])],
        ["accepted values, every elution group", fmt(own["andes_any_site"]["rows"])],
        ["of these, from a run without an identification of the group", fmt(own["andes_any_site"]["rows_transferred"])],
        ["of the accepted values, of groups whose link sites are not resolved (not scored)", fmt(read["site_unresolved"])],
        ["accepted values of site-resolved elution groups", fmt(own["andes"]["rows"])],
        ["residue pairs with a site-resolved elution group", fmt(own["andes"]["residue_pairs"])],
        ["residue pairs that only unresolved groups name (not scored)", fmt(read["residue_pairs_only_unresolved"])],
    ]
    return table(["", "count"], ["left", "right"], rows)


def xlq_andes_run(data):
    """Cost of the andes run behind results/xl_quant_hsa_dilution_andes.json."""
    run = data["xl_quant_hsa_dilution_andes_run"]
    names = {"search": "cross-link search", "fdr": "cohort FDR (`andes cohort xl-fdr`)",
             "quant": "the search again, with quantification and match between runs"}
    def scaled(u, key, divisor):
        return None if u.get(key) is None else u[key] / divisor

    def label(step):
        if step.startswith("quant_t"):
            return f"the same at `--quant-transfer-fdr {step.removeprefix('quant_t')}`, for the curve"
        return names.get(step, step)

    rows = [[label(step), fmt(u["wall_s"] / 60, ".1f"), fmt(scaled(u, "cpu_s", 60), ".1f"),
             fmt(scaled(u, "max_rss_mb", 1024), ".1f")] for step, u in run["steps"].items()]
    return table(["step", "wall (min)", "CPU (min)", "peak memory (GB)"], ["left", "right", "right", "right"], rows)


def xlq_andes_clasen(data):
    """andes on the two Clasen runs, which hold cross-links of different proteins."""
    arm = data["xl_quant_transfer_clasen_andes"]["arms"]["andes"]
    depth, transfers = arm["own"]["depth"], arm["own"]["transfers"]
    rows = [
        ["runs with a truth", fmt(transfers["runs_with_truth"])],
        ["residue pairs quantified (site-resolved)", fmt(depth["residue_pairs"])],
        ["values from an identification in the run", fmt(transfers["identified"])],
        ["of these, of a residue pair outside the run's interaction groups", fmt(transfers["identified_absent"])],
        ["values transferred between the runs", fmt(transfers["transferred"])],
        ["of these, false", fmt(transfers["false_transfers"])],
    ]
    return table(["", "count"], ["left", "right"], rows)


XLQ_LINKER_RUNS = (("0.01", "andes_t0.01"), ("0.05", "andes"), ("0.1", "andes_t0.1"), ("0.2", "andes_t0.2"),
                   ("0.5", "andes_t0.5"))


def xlq_linker_of(dataset):
    """Run -> linker of a design of runs of another linker."""
    manifest = json.loads((HERE / "xl" / "quant" / "datasets.json").read_text(encoding="utf-8"))
    return {r["run"]: r["linker"] for d in manifest if d["name"] == dataset for r in d["runs"]}


def xlq_share(false, total):
    return "—" if not total else f"{100 * false / total:.1f} %"


def xlq_linker_reported(data, dataset, other):
    """andes on the library cross-linked with DSSO and with another linker, searched for DSSO, one
    quantification run per transfer q-value threshold: the transfers it reports. Every transfer
    into a run of the other linker is false; in a DSSO run, those of a cross-link outside the
    library are (wrong identities carried into the run)."""
    arms = data[f"xl_quant_{dataset}_andes"]["arms"]
    linker = xlq_linker_of(dataset)
    rows = []
    for threshold, name in XLQ_LINKER_RUNS:
        by_run = arms[name]["own"]["transfers"]["by_run"]
        dsso = [c for r, c in by_run.items() if linker[r] == "DSSO"]
        into_other = sum(c["transferred"] for r, c in by_run.items() if linker[r] == other)
        into_dsso = sum(c["transferred"] for c in dsso)
        outside = sum(c["false_transfers"] for c in dsso)
        rows.append([threshold, fmt(into_dsso), fmt(outside), fmt(into_other), fmt(into_dsso + into_other),
                     fmt(outside + into_other), xlq_share(outside + into_other, into_dsso + into_other)])
    header = ["`--quant-transfer-fdr` of the run", "transfers into DSSO runs", "of these, outside the library",
              f"transfers into {other} runs", "all transfers", "false for certain", "share"]
    return table(header, ["left"] + ["right"] * 6, rows)


def xlq_linker_runs(data, dataset, arm):
    """Per run of a design of runs of another linker, in the arm of one transfer threshold: the
    values andes identifies and transfers, and those that cannot be in the run."""
    by_run = data[f"xl_quant_{dataset}_andes"]["arms"][arm]["own"]["transfers"]["by_run"]
    linker = xlq_linker_of(dataset)
    empty = {"identified": 0, "identified_absent": 0, "transferred": 0, "false_transfers": 0}
    rows = [[f"`{run}`", linker[run], fmt(by_run.get(run, empty)["identified"]),
             fmt(by_run.get(run, empty)["identified_absent"]), fmt(by_run.get(run, empty)["transferred"]),
             fmt(by_run.get(run, empty)["false_transfers"])]
            for run in sorted(linker, key=lambda r: (linker[r] != "DSSO", r))]
    header = ["run", "linker", "identified", "of these, cannot be in the run", "transferred",
              "of these, cannot be in the run"]
    return table(header, ["left", "left", "right", "right", "right", "right"], rows)


def xlq_linker_calibration(data, dataset, other):
    """Every transfer andes scored on a design of runs of another linker, before acceptance and
    peak claims, at q-value limits: those into a run of the other linker are false peaks for
    certain, those of a cross-link outside the library in a DSSO run are wrong identities. Their
    share is a lower bound of the false share in this experiment."""
    t = data[f"xl_quant_{dataset}_andes"]["arms"]["andes_attempts"]["own"]["transfers"]
    linker = xlq_linker_of(dataset)
    rows = []
    for lim, v in t["at_quant_q"].items():
        by_run = t["at_quant_q_by_run"][lim]
        into_other = sum(c["transferred"] for r, c in by_run.items() if linker[r] == other)
        outside = sum(c["false_transfers"] for r, c in by_run.items() if linker[r] == "DSSO")
        rows.append([lim, fmt(v["transferred"]), fmt(into_other), xlq_share(into_other, v["transferred"]),
                     fmt(outside), xlq_share(into_other + outside, v["transferred"])])
    header = ["`quant_q` at most", "scored transfers", f"into {other} runs", "share",
              "outside the library, in DSSO runs", "share of both"]
    return table(header, ["left"] + ["right"] * 5, rows)


def xlq_library_of():
    """Run -> library of the design of two libraries."""
    manifest = json.loads((HERE / "xl" / "quant" / "datasets.json").read_text(encoding="utf-8"))
    return {r["run"]: r["library"] for d in manifest if d["name"] == "transfer_libraries_matzinger" for r in d["runs"]}


def xlq_library_counts(t, i, library, runs):
    """Transfers, false peaks and wrong identities of the runs of one library: `t` and `i` are the
    per-run counts of the run's own truth and of the identity truth."""
    rs = [r for r in runs if library is None or runs[r] == library]
    n = sum(t.get(r, {}).get("transferred", 0) for r in rs)
    wrong = sum(i.get(r, {}).get("false_transfers", 0) for r in rs)
    false = sum(t.get(r, {}).get("false_transfers", 0) for r in rs)
    return n, false - wrong, wrong


def xlq_libraries_reported(data):
    """andes on the main and the enrichable library, three DSSO runs each, one quantification run
    per transfer threshold: the transfers it reports into the runs of each library, those of a
    cross-link of the other library only (false peaks: the run holds none of them) and those of
    a cross-link in neither library (wrong identifications)."""
    arms = data["xl_quant_transfer_libraries_matzinger_andes"]["arms"]
    runs = xlq_library_of()
    rows = []
    for threshold, name in XLQ_LINKER_RUNS:
        own = arms[name]["own"]
        t, i = own["transfers"]["by_run"], own["identities"]["by_run"]
        cells = [threshold]
        for library in ("main", "enrichable", None):
            n, peaks, wrong = xlq_library_counts(t, i, library, runs)
            cells += [fmt(n), fmt(peaks), fmt(wrong)] if library else [fmt(n), xlq_share(peaks, n), xlq_share(wrong, n)]
        rows.append(cells)
    header = ["`--quant-transfer-fdr` of the run", "into main-library runs", "false peaks", "wrong identities",
              "into enrichable-library runs", "false peaks", "wrong identities", "all transfers",
              "false peaks", "wrong identities"]
    return table(header, ["left"] + ["right"] * 9, rows)


def xlq_libraries_calibration(data):
    """Every transfer andes scored on the design of two libraries, before acceptance and peak
    claims, at q-value limits: the false peaks (a cross-link the recipient's library lacks but the
    other holds) and the wrong identifications (a cross-link of neither library)."""
    own = data["xl_quant_transfer_libraries_matzinger_andes"]["arms"]["andes_attempts"]["own"]
    t, i = own["transfers"], own["identities"]
    rows = []
    for lim, v in t["at_quant_q"].items():
        wrong = i["at_quant_q"][lim]["false_transfers"]
        peaks = v["false_transfers"] - wrong
        rows.append([lim, fmt(v["transferred"]), fmt(peaks), xlq_share(peaks, v["transferred"]), fmt(wrong),
                     xlq_share(peaks + wrong, v["transferred"])])
    header = ["`quant_q` at most", "scored transfers", "false peaks", "share", "wrong identities", "share of both"]
    return table(header, ["left"] + ["right"] * 5, rows)


def xlq_libraries_runs(data):
    """Per run of the design of two libraries, at the default transfer threshold: identified and
    transferred values, false peaks and wrong identities."""
    own = data["xl_quant_transfer_libraries_matzinger_andes"]["arms"]["andes"]["own"]
    t, i = own["transfers"]["by_run"], own["identities"]["by_run"]
    runs = xlq_library_of()
    empty = {"identified": 0, "identified_absent": 0, "transferred": 0, "false_transfers": 0}
    rows = []
    for run in sorted(runs, key=lambda r: (runs[r] != "main", r)):
        a, b = t.get(run, empty), i.get(run, empty)
        rows.append([f"`{run}`", runs[run], fmt(a["identified"]), fmt(a["identified_absent"]),
                     fmt(a["transferred"]), fmt(a["false_transfers"] - b["false_transfers"]), fmt(b["false_transfers"])])
    header = ["run", "library", "identified", "of these, not of the run's library", "transferred", "false peaks",
              "wrong identities"]
    return table(header, ["left", "left"] + ["right"] * 5, rows)


def xlq_andes_replicates(data):
    """andes on the HSA replicates next to the published Skyline CV reports, per replicate group
    that andes was run on."""
    arms = data["xl_quant_hsa_replicates_andes"]["arms"]
    published = data["xl_quant_hsa_replicates_published"]["cv_reports"]
    rows = []
    for group, report in published.items():
        if f"andes_{group}" not in arms:
            continue
        own = arms[f"andes_{group}"]["own"]
        precursors, pairs = own["precision_precursor"][group], own["precision"][group]
        centred = own["precision_precursor_centred"][group]
        identified = arms[f"andes_{group}_identified"]["own"]["precision_precursor"][group]
        any_site = arms[f"andes_{group}_any_site"]["own"]["precision_precursor"][group]
        null = own["null_calls"][group]
        rows.append([
            group, fmt(precursors["runs"]),
            fmt(report["precursors"]), percent(report["median_cv"]["precursor"], 1),
            fmt(precursors["complete"]), percent(precursors["median_cv_complete"], 1),
            percent(centred["median_cv_complete"], 1),
            fmt(identified["complete"]), percent(identified["median_cv_complete"], 1),
            fmt(any_site["complete"]), percent(any_site["median_cv_complete"], 1),
            fmt(pairs["complete"]), percent(pairs["completeness"]), percent(pairs["median_cv_complete"], 1),
            f"{null['false_calls']} of {null['tested']}",
        ])
    header = ["replicates", "runs", "Skyline report: precursors", "median CV",
              "andes: precursors in every run", "median CV", "median CV, runs centred",
              "without transfers", "median CV",
              "every elution group (diagnostic)", "median CV",
              "residue pairs in every run", "share of its residue pairs", "median CV",
              "residue pairs called changed between halves"]
    return table(header, ["left"] + ["right"] * (len(header) - 1), rows)


def xlq_andes_replicate_offsets(data):
    """Per run of each replicate group that andes was run on: its offset from the group in the
    andes values and the values identified in it, which no quantity enters."""
    arms = data["xl_quant_hsa_replicates_andes"]["arms"]
    rows = []
    for group in ("injection", "reaction"):
        own = arms.get(f"andes_{group}", {}).get("own")
        if not own or "identified_per_run" not in own:
            continue
        offsets = own["run_offsets"][group]["offsets"]
        counts = data["xl_quant_hsa_replicates_identified"]["andes_matches"]
        runs = [r for r in offsets if offsets[r] is not None]
        x = [offsets[r] for r in runs]
        y = [counts[r] for r in runs]
        mx, my = sum(x) / len(x), sum(y) / len(y)
        sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
        sxx = sum((a - mx) ** 2 for a in x)
        syy = sum((b - my) ** 2 for b in y)
        r = sxy / (sxx * syy) ** 0.5 if sxx > 0 and syy > 0 else None
        rows.append([group, ", ".join(fmt(v, "+.2f") for v in x), ", ".join(fmt(v) for v in y),
                     fmt(r, ".2f"), percent(own["run_offsets"][group]["cv"])])
    header = ["replicates", "offset of each run (log2, in run order)",
              "cross-link matches of each run (before measurement)", "correlation", "CV of the offsets alone"]
    return table(header, ["left", "left", "left", "right", "right"], rows)


def xlq_injections(data):
    """The offsets of the injections of each dilution level, every-peak arm."""
    groups = data["xl_quant_hsa_dilution"]["arms"]["skyline"]["own"]["run_offsets"]
    rows = [[f"{level}×", ", ".join(fmt(v, "+.2f") for v in g["offsets"].values()), fmt(g["spread"], ".2f")]
            for level, g in groups.items()]
    return table(["level", "offsets of its injections (log2)", "spread"], ["left", "left", "right"], rows)


def xlq_replicates(data):
    """The published Skyline CV reports of the HSA replicates."""
    rows = [[group, fmt(g["precursors"]),
             *[percent(g["median_cv"].get(ion), 1) for ion in ("precursor", "precursor [M+1]", "precursor [M+2]")]]
            for group, g in data["xl_quant_hsa_replicates_published"]["cv_reports"].items()]
    header = ["replicates", "precursors", "median CV, monoisotopic peak", "M+1", "M+2"]
    return table(header, ["left", "right", "right", "right", "right"], rows)


def xlq_document(data):
    """What the published Skyline document of the HSA dilution holds, and the checks of its reader."""
    doc = data["xl_quant_hsa_dilution_published"]["skyline_document"]
    read, iso, psm = doc["read"], doc["site_isomers"], doc["xifdr_psms"]
    rows = [
        ["cross-linked pseudo-peptides", fmt(read["peptides"] - read["decoy"] - read["not_crosslink"])],
        ["precursors", fmt(iso["precursors"])],
        ["peaks", fmt(read["peaks"])],
        ["peaks with an area of zero (read as missing)", fmt(read["zero_area"])],
        ["residue pairs in the document", fmt(psm["residue_pairs_document"])],
        ["residue pairs of the target-target matches of the xiFDR file", fmt(psm["residue_pairs_xifdr"])],
        ["residue pairs in both", fmt(psm["shared"])],
        ["site-isomer sets", fmt(iso["site_isomer_sets"])],
        ["precursors in site-isomer sets", fmt(iso["precursors_in_sets"])],
        ["of these, with a peak that overlaps another site's peak in a run", fmt(iso["overlapping"])],
    ]
    return table(["", "count"], ["left", "right"], rows)


XLR_SINGLE = ("single_s42", "single_s1", "single_s2", "single_s3")
XLR_FINAL = ("final_s1", "final_s11", "final_s21")


def xlr_pct_range(vals):
    lo, hi = min(vals), max(vals)
    a, b = f"{100 * lo:.1f}", f"{100 * hi:.1f}"
    return f"{a} %" if a == b else f"{a}–{b} %"


def xlr_s_range(vals):
    lo, hi = f"{min(vals):.1f}", f"{max(vals):.1f}"
    return lo if lo == hi else f"{lo}–{hi}"


def xlr_fdp(entry):
    """The actual false share of a run or total entry, from its counts (its `fdp` field is rounded
    to 4 decimals, and rounding that again to 0.1 % can be off by one in the last digit)."""
    return entry["false"] / entry["csm"] if entry["csm"] else 0.0


def xlr_worst(entry):
    """The worst false share of a link class with at least 50 accepted CSMs, from the counts."""
    return max([f / c for c, f in entry["classes"].values() if c >= 50] or [0.0])


def xlr_runs(data, group):
    """Cross-link rescoring, one row per run of `group` (main or heldout) of results/xl_rescore.json:
    true CSMs at q <= 1 % for the pair score (A), one model per seed and the mean of 10 per draw,
    and the actual false share and worst class of A and of the mean of 10."""
    r = data["xl_rescore"]
    arms = r["arms"]
    a = arms["A"]
    rows = []
    for n in r["datasets"][group]:
        f = [arms[k]["runs"][n] for k in XLR_FINAL]
        rows.append([n, fmt(a["runs"][n]["true"]),
                     " / ".join(fmt(arms[k]["runs"][n]["true"]) for k in XLR_SINGLE),
                     " / ".join(fmt(x["true"]) for x in f),
                     f"{percent(xlr_fdp(a['runs'][n]), 1)}; {xlr_pct_range([xlr_fdp(x) for x in f])}",
                     f"{percent(xlr_worst(a['runs'][n]), 1)}; {xlr_pct_range([xlr_worst(x) for x in f])}"])
    t = {k: arms[k]["totals"][group] for k in ("A",) + XLR_SINGLE + XLR_FINAL}
    rows.append(["**true CSMs at q ≤ 1 %**", f"**{fmt(t['A']['true'])}**",
                 " / ".join(fmt(t[k]["true"]) for k in XLR_SINGLE),
                 "**" + " / ".join(fmt(t[k]["true"]) for k in XLR_FINAL) + "**",
                 f"{percent(xlr_fdp(t['A']), 1)}; {xlr_pct_range([xlr_fdp(t[k]) for k in XLR_FINAL])}", ""])
    rows.append(["**true CSMs at actual 1 %** (`@act`)", fmt(t["A"]["act"]),
                 " / ".join(fmt(t[k]["act"]) for k in XLR_SINGLE),
                 " / ".join(fmt(t[k]["act"]) for k in XLR_FINAL), "", ""])
    header = ["Dataset", "A: pair score", "one model, seeds 42 / 1 / 2 / 3", "mean of 10, base seeds 1 / 11 / 21",
              "false share: A; mean of 10", "worst class: A; mean of 10"]
    return table(header, ["left", "right", "right", "right", "right", "right"], rows)


def xlr_spread(data):
    """Cross-link rescoring: the seed spread of one model and of the mean of 10 (results/xl_rescore.json)."""
    sp = data["xl_rescore"]["seed_spread"]
    one, ten = sp["single model, seeds 42/1/2/3"], sp["mean of 10, base seeds 1/11/21"]
    rows = []
    for group, label in (("main", "11 runs"), ("heldout", "4 held-out runs")):
        o, m = one[group], ten[group]
        rows += [
            [f"{label}: true CSMs at q ≤ 1 %, lowest–highest draw", fmt([min(o["totals"]), max(o["totals"])]),
             fmt([min(m["totals"]), max(m["totals"])])],
            [f"{label}: sum over runs of each run's range", fmt(o["sum_of_run_ranges"]), fmt(m["sum_of_run_ranges"])],
            [f"{label}: runs below A, per draw", ", ".join(map(str, o["runs_below_A_per_draw"])),
             ", ".join(map(str, m["runs_below_A_per_draw"]))],
        ]
    return table(["", "one model, seeds 42 / 1 / 2 / 3", "mean of 10, base seeds 1 / 11 / 21"],
                 ["left", "right", "right"], rows)


def xlr_cost(data):
    """Cross-link rescoring cost per run (results/xl_rescore.json): the search without and with
    --rescore (one model, B) and the rescoring step of the mean of 10 in the cohort runs."""
    r = data["xl_rescore"]
    arms = r["arms"]
    rows = []
    for n in r["datasets"]["main"] + r["datasets"]["heldout"]:
        a, b = arms["A2"]["runs"][n], arms["B"]["runs"][n]
        steps = [arms[k]["runs"][n]["rescore_step_s"] for k in XLR_FINAL]
        walls = [arms[k]["runs"][n]["wall_s"] for k in XLR_FINAL]
        rows.append([n, f"{a['wall_s']:.1f} / {b['wall_s']:.1f}", f"{a['cpu_s']:.1f} / {b['cpu_s']:.1f}",
                     f"{a['max_rss_mb']:,.0f} / {b['max_rss_mb']:,.0f}", f"{b['rescore_step_s']:.1f}",
                     xlr_s_range(steps), xlr_s_range(walls)])
    header = ["Dataset", "search wall s (no rescoring / one model)", "CPU s", "peak RSS MB",
              "rescoring step s, one model", "rescoring step s, mean of 10", "cohort wall s, mean of 10"]
    return table(header, ["left"] + ["right"] * 6, rows)


XLR_IA_OPTIONS = {
    "a": "own q-value class (31a3eba, 7c46da6)",
    "b": "merged into inter for the q-values",
    "c": "own class, on the pair score",
    "d": "the q-value of an inter row of the same score",
    "e1": "the larger of a and d",
    "e2": "own class only with at least 1,000 TT rows, else b",
    "e4": "no q-value, never accepted (6b98a22)",
}


def xlr_ia(data):
    """The inter_ambiguous options of the offline study (results/xl_rescore.json): true CSMs at
    q <= 1 % with the mean of 10 (three draws) and the failed safety checks, main and held-out."""
    o = data["xl_rescore"]["offline_study"]["inter_ambiguous_options"]
    rows = []
    for opt, label in XLR_IA_OPTIONS.items():
        m, h = o["main"][opt]["k10"], o["heldout"][opt]["k10"]
        rows.append([f"({opt}) {label}", " / ".join(fmt(x) for x in m["true"]), fmt(m["s_failures"]),
                     f"{m['largest_excess_pt']:.1f}" if m["s_failures"] else "—",
                     " / ".join(fmt(x) for x in h["true"]), fmt(h["s_failures"])])
    header = ["inter_ambiguous", "11 runs: true CSMs at q ≤ 1 %, draws 1 / 2 / 3", "failed checks",
              "largest excess, points", "held-out: true CSMs, draws 1 / 2 / 3", "held-out: failed checks"]
    return table(header, ["left", "right", "right", "right", "right", "right"], rows)


XLR_VARIANTS = [
    ("one model per class (31a3eba)", "single_model.seeds_1_10", "seeds 1–10"),
    ("one model per class (31a3eba)", "single_model.seeds_1_30", "seeds 1–30"),
    ("mean of 10 models (adopted)", "seed_ensemble.mean_k10", "3 draws of 10"),
    ("mean of 5 models", "seed_ensemble.mean_k5", "3 draws of 5"),
    ("mean of 10 within-class ranks", "seed_ensemble.rank_k10", "3 draws of 10"),
    ("engine FDR 5 % for training and folds", "labels.fdr5.seeds_1_10", "seeds 1–10"),
    ("trained on TT against DD only", "labels.tt_dd", "seeds 1–5"),
    ("TT against DD and TD − DD random TD rows", "labels.td_match", "seeds 1–5"),
    ("each model on its own classes' rows", "per_class_pool.pcp", "seeds 1–5"),
    ("as above, intra model on intra + homotypic rows", "per_class_pool.pcp_ih", "seeds 1–5"),
    ("rank average of model and pair score", "pair_score_anchor.anchor_rankavg", "seeds 1–10"),
    ("model or pair score per class, by AUC", "pair_score_anchor.anchor_select_auc", "seeds 1–10"),
]


def xlr_variants(data):
    """The rescoring variants of the offline study on the 11 main runs (results/xl_rescore.json):
    true CSMs at q <= 1 % over seeds or draws, the summed per-run sd and the runs below A."""
    o = data["xl_rescore"]["offline_study"]
    rows = []
    for label, path, seeds in XLR_VARIANTS:
        v = o
        for k in path.split("."):
            v = v[k]
        t = v.get("totals")
        t = list(t.values()) if isinstance(t, dict) else t
        lo, mean, hi = (min(t), sum(t) / len(t), max(t)) if t else (v["min"], v["mean"], v["max"])
        sd = v.get("sum_sd", v.get("sum_of_run_sd"))
        below = v.get("runs_any_below_A", v.get("runs_any_below"))
        if below is None and isinstance(v.get("below_A"), list):
            below = len(v["below_A"])
        rows.append([label, seeds, f"{lo:,} / {round(mean):,} / {hi:,}", "—" if sd is None else f"{round(sd):,}",
                     "—" if below is None else str(below)])
    header = ["variant", "seeds", "true CSMs at q ≤ 1 %, lowest / mean / highest", "sum of per-run sd",
              "runs below A on a seed or draw"]
    return table(header, ["left", "left", "right", "right", "right"], rows)


XLF_SEEDS = (1, 11, 21)
XLF_VARIANTS = ("V0", "V1", "V2")


def xlf_draws(data, v):
    a = data["xl_fragment_features"]["arms"]
    return [a[f"{v}_s{s}"] for s in XLF_SEEDS]


def xlf_runs(data, group):
    """Fragment evidence in the rescoring, one row per run of `group` (results/xl_fragment_features.json):
    true CSMs at q <= 1 % for A and for the three pre-set variants over the three draws, and the actual
    false share and worst class of each."""
    r = data["xl_fragment_features"]
    a = r["arms"]["A"]
    draws = {v: xlf_draws(data, v) for v in XLF_VARIANTS}
    rows = []
    for n in r["datasets"][group]:
        runs = {v: [x["runs"][n] for x in draws[v]] for v in XLF_VARIANTS}
        rows.append([n, fmt(a["runs"][n]["true"]),
                     *(" / ".join(fmt(x["true"]) for x in runs[v]) for v in XLF_VARIANTS),
                     "; ".join([percent(xlr_fdp(a["runs"][n]), 1)]
                               + [xlr_pct_range([xlr_fdp(x) for x in runs[v]]) for v in XLF_VARIANTS]),
                     "; ".join([percent(xlr_worst(a["runs"][n]), 1)]
                               + [xlr_pct_range([xlr_worst(x) for x in runs[v]]) for v in XLF_VARIANTS])])
    t = {v: [x["totals"][group] for x in draws[v]] for v in XLF_VARIANTS}
    ta = a["totals"][group]
    rows.append(["**true CSMs at q ≤ 1 %**", f"**{fmt(ta['true'])}**",
                 *("**" + " / ".join(fmt(x["true"]) for x in t[v]) + "**" for v in XLF_VARIANTS),
                 "; ".join([percent(xlr_fdp(ta), 1)] + [xlr_pct_range([xlr_fdp(x) for x in t[v]]) for v in XLF_VARIANTS]),
                 ""])
    rows.append(["**true CSMs at actual 1 %** (`@act`)", fmt(ta["act"]),
                 *(" / ".join(fmt(x["act"]) for x in t[v]) for v in XLF_VARIANTS), "", ""])
    header = ["Dataset", "A: pair score", "V0: without the columns (6b98a22)", "V1: all 20 (adopted)",
              "V2: 8 of the 20", "false share: A; V0; V1; V2", "worst class: A; V0; V1; V2"]
    return table(header, ["left"] + ["right"] * 6, rows)


def xlf_kinds(data):
    """Fragment evidence in the rescoring: accepted CSMs and false shares per link class and per pair kind
    (the PIN's full_pair), summed over the runs, as a range over the three draws; A's per class from
    its runs (A has no pair kind)."""
    r = data["xl_fragment_features"]
    rows = []
    for group, label in (("main", "11 runs"), ("heldout", "4 held-out runs")):
        a = r["arms"]["A"]
        ta = a["totals"][group]
        a_cls = []
        for c in ("intra", "inter"):
            n = sum(a["runs"][x]["classes"][c][0] for x in r["datasets"][group])
            f = sum(a["runs"][x]["classes"][c][1] for x in r["datasets"][group])
            a_cls.append(f"{fmt(n)}; {100 * f / n:.2f} %")
        rows.append([f"{label}: A", *a_cls, "", "", "", "", percent(xlr_fdp(ta), 2)])
        for v in XLF_VARIANTS:
            t = [x["totals"][group] for x in xlf_draws(data, v)]

            def acc(get):
                lo, hi = min(get(x)[0] for x in t), max(get(x)[0] for x in t)
                return fmt(lo) if lo == hi else fmt([lo, hi])

            def share(get):
                vals = [get(x)[1] / get(x)[0] for x in t]
                lo, hi = f"{100 * min(vals):.2f}", f"{100 * max(vals):.2f}"
                return f"{lo} %" if lo == hi else f"{lo}–{hi} %"

            cls = [lambda x, c=c: x["classes"][c] for c in ("intra", "inter")]
            kind = [lambda x, k=k: x["pair_kind"][k] for k in ("full", "half")]
            rows.append([f"{label}: {v}", *(f"{acc(g)}; {share(g)}" for g in cls),
                         acc(kind[0]), share(kind[0]), acc(kind[1]), share(kind[1]),
                         share(lambda x: (x["csm"], x["false"]))])
    header = ["", "intra: accepted; false share", "inter: accepted; false share", "full pairs: accepted",
              "full pairs: false share", "half pairs: accepted", "half pairs: false share", "all: false share"]
    return table(header, ["left"] + ["right"] * 7, rows)


def xlf_rule(data):
    """The pre-set decision rule for V1 and V2 on the main and the held-out runs
    (results/xl_fragment_features.json, decision)."""
    d = data["xl_fragment_features"]["decision"]
    cols = [(g, v) for g in ("main", "heldout") for v in ("V1", "V2")]

    def ok(b):
        return "yes" if b else "**no**"

    rows = [
        ["S1–S3 checks failed (of 3 × runs × draws)", *(fmt(len(d[g][v]["safety_failures"])) for g, v in cols)],
        ["(2) lowest total over the draws; V0's highest",
         *(f"{d[g][v]['min_total']:,}; {d[g][v]['V0_max_total']:,} ({ok(d[g][v]['c2_above_V0'])})" for g, v in cols)],
        ["(3a) non-cleavable DSS run: highest intra false share; V0's",
         *(f"{percent(max(d[g][v]['intra_fdp']), 2)}; {percent(max(d[g][v]['V0_intra_fdp']), 2)} ({ok(d[g][v]['c3a'])})"
           for g, v in cols)],
        ["(3b) non-cleavable DSS run: lowest true CSMs; bound",
         *(f"{min(d[g][v]['true_non_cleavable']):,}; {d[g][v]['c3b_bound']:,} ({ok(d[g][v]['c3b'])})" for g, v in cols)],
        ["qualifies", *(ok(d[g][v]["qualifies"]) for g, v in cols)],
    ]
    header = ["check", "11 runs: V1", "11 runs: V2", "held-out: V1", "held-out: V2"]
    return table(header, ["left"] + ["right"] * 4, rows)


XLQ_LABEL_LEVELS = (("0", "1:1"), ("1", "1:2"), ("2", "1:4"))


def xlq_label_runs(data):
    """Every andes search of the labelled BS3-d0/d4 design (results/xl_quant_label_fischer_andes_run.json),
    failed and superseded ones included, with the settings that differ between them."""
    run = data["xl_quant_label_fischer_andes_run"]
    rows = []
    for r in run["rounds"]:
        for a in r["arms"]:
            kind = "null control" if a["null_control"] else ("tuned" if a["tuned"] else "default")
            rescore = "—" if a["rescore"] is None else ("yes" if a["rescore"] else "no")
            wall = None if a["wall_s"] is None else a["wall_s"] / 60
            cpu = None if a["cpu_s"] is None else a["cpu_s"] / 60
            rows.append([r["round"], r["commit"] or "uncommitted", f"`{a['arm']}`", kind, rescore, fmt(a["xl_fdr"]),
                         fmt(a["threads"]), fmt(a["exit"]), fmt(wall, ".1f"), fmt(cpu, ".1f"),
                         fmt(a["max_rss_gb"], ".1f"), a["outcome"] or "—"])
    header = ["round", "commit", "arm", "arm kind", "`--rescore`", "`--xl-fdr`", "threads", "exit", "wall (min)",
              "CPU (min)", "peak memory (GB)", "outcome"]
    return table(header, ["left"] * 4 + ["left", "right", "right", "right", "right", "right", "right", "left"], rows)


def xlq_label_identification(data):
    """Cross-link matches and residue pairs of each labelled search, per linker form, with the
    entrapment matches (E. coli proteins, all false)."""
    d = data["xl_quant_label_fischer_andes"]
    rows = []
    groups = [("arms", d["arms"]), ("null", d["null"]), ("search_only", d["search_only"])]
    for _, arms in groups:
        for name, a in arms.items():
            i = a["identification"]
            per = i["csm_intra_by_linker"]

            def ttd(c):
                return f"{c['TT']} / {c['TD']} / {c['DD']}"
            forms = "; ".join(f"{lk}: {ttd(v['q0.01'])}" for lk, v in per.items())
            rp = i["residue_pair_intra"]
            ent = i["entrapment_csm"]
            rows.append([f"`{name}`", ttd(i["csm_intra"]["q0.01"]), forms, ttd(i["csm_intra"]["q0.05"]),
                         fmt(rp["all"]["TT"]), fmt(rp["lowest_q"], ".4f"), fmt(rp["q0.01"]["TT"]),
                         fmt(rp.get("q0.065", {}).get("TT")), fmt(rp["q0.1"]["TT"]),
                         f"{ent['q0.01']['entrapment']} of {ent['q0.01']['tt']:,}",
                         f"{ent['q0.05']['entrapment']} of {ent['q0.05']['tt']:,}"])
    header = ["arm", "intra CSMs at q ≤ 1 % (TT / TD / DD)", "per form at q ≤ 1 %", "intra CSMs at q ≤ 5 %",
              "target intra residue pairs", "their lowest q", "at q ≤ 0.01", "at q ≤ 0.065", "at q ≤ 0.1",
              "E. coli CSMs at q ≤ 1 %", "at q ≤ 5 %"]
    return table(header, ["left"] + ["right"] * 10, rows)


def xlq_label_ratio_cells(levels):
    cells = []
    for key, _ in XLQ_LABEL_LEVELS:
        v = levels.get(key)
        if not v or not v["n"]:
            cells.append("—")
            continue
        rng = v["replicate_median_range"]
        cells.append(f"{v['median']:+.2f} [{v['iqr'][0]:+.2f}, {v['iqr'][1]:+.2f}] (n {v['n']}; "
                     f"replicates {rng[0]:+.2f} to {rng[1]:+.2f})")
    return cells


def xlq_label_ratios(data):
    """Median log2(d4/d0) per mixing level, with the interquartile range, the count and the range
    of the replicate medians, next to the paper's medians. Expected: 0, 1, 2."""
    d = data["xl_quant_label_fischer_andes"]
    rows = []
    for name, a in d["arms"].items():
        q = a["quantification"]
        h = a["harness"]["own"]["labelled"]
        tag = f"`{name}`" + (" (tuned)" if name.startswith("Liso") else "")
        views = [("every accepted ratio", q["ratio_levels_accepted"]),
                 ("harness: site-resolved precursors", h["precursor"]),
                 ("harness: residue pairs", h["residue_pair"]),
                 ("residue-pair table, labels on the same number of values", q["residue_pair_table"]["same_values"]),
                 ("residue-pair table, every quotient", q["residue_pair_table"]["all"])]
        for view, r in views:
            fit = r["fit_level_medians"] or {}
            rows.append([tag, view, *xlq_label_ratio_cells(r["levels"]), fmt(fit.get("slope"), ".2f"),
                         fmt(fit.get("intercept"), "+.2f")])
    for tool, m in d["published"]["median_log2_ratio"].items():
        x = [m[k] for k, _ in XLQ_LABEL_LEVELS]
        slope = (x[2] - x[0]) / 2
        icpt = sum(x) / 3 - slope
        rows.append([f"paper: {tool}", "published medians", *(f"{v:+.2f}" for v in x), f"{slope:.2f}", f"{icpt:+.2f}"])
    header = ["arm", "values", *(f"d0:d4 {lab} (expected {k})" for k, lab in XLQ_LABEL_LEVELS),
              "slope on expected", "intercept"]
    return table(header, ["left", "left", "right", "right", "right", "right", "right"], rows)


def xlq_label_channels(data):
    """Channel values of each labelled search: status per channel, the ratios, and where the
    retention-time shift of the heavy channel was learnt."""
    d = data["xl_quant_label_fischer_andes"]
    rows = []
    for name, a in list(d["arms"].items()) + list(d["null"].items()):
        q = a["quantification"]
        st = q["channel_status"]
        cells = []
        for lab, c in st.items():
            cells.append(f"{lab}: {c.get('identified', 0)} / {c.get('not_quantifiable', 0)} / {c.get('none', 0)}")
        if "ratios" in q and isinstance(q["ratios"], dict) and "all" in q["ratios"]:
            ratios = f"{q['ratios']['all']} ({q['ratios']['accepted_site_resolved']} site-resolved)"
            levels = ", ".join(f"{k} {v}" for k, v in q["rt_shift_level"].items())
            shift = q["rt_shift_ion_s"]
            ion = f"{shift['median']:+.1f} s [{shift['iqr'][0]:+.1f}, {shift['iqr'][1]:+.1f}]" if shift["n"] else "—"
            pooled = sorted({(s["shift_s"], s["links"], s["level"]) for s in q["channel_shifts"]})
            run_level = "; ".join(f"{sh:+.2f} s from {n} links ({lvl})" for sh, n, lvl in pooled)
        else:
            ratios = fmt(q["ratios"]["n"])
            levels, ion = "—", "—"
            run_level = "; ".join(sorted({f"{s['shift_s']:+.2f} s from {s['links']} links ({s['level']})"
                                          for s in q["channel_shifts"]}))
        rows.append([f"`{name}`", fmt(q["rows"]), *cells, ratios, run_level, levels, ion])
    header = ["arm", "precursor values (precursor, run)", "light: identified / not quantifiable / none",
              "heavy: identified / not quantifiable / none", "ratios", "heavy shift per run (level)",
              "shift level of identified heavy channels", "shift learnt per ion: median [IQR]"]
    return table(header, ["left", "right", "left", "left", "right", "left", "left", "left"], rows)


def xlq_label_checks(data):
    """The checks of the labelled searches: ratio SE against the replicate scatter, heavy
    channels that are not quantifiable, elution groups, entrapment, and the values left at the
    residue-pair q-value floor."""
    d = data["xl_quant_label_fischer_andes"]
    rows = []
    for name, a in d["arms"].items():
        q = a["quantification"]
        se = q["se_calibration_accepted"]
        ov = q["overlap"]
        load = ov["light_m3_load_on_heavy_m1"]
        nom = ov["light_m3_load_on_heavy_m1_at_design_ratio"]
        g = q["elution_groups"]
        m = g.get("matches_per_group", {})
        al = g["alignment_from_cross_links"]
        sds = sorted(v["residual_robust_sd_s"] for v in al["runs"].values() if "residual_robust_sd_s" in v)
        ent = q["entrapment_features"]
        cmp_ = q["at_compare_xl_fdr"]
        rows += [
            [f"`{name}`", "ratio SE: replicate SD over median reported SE (precursors with a ratio in all 3 runs of a level)",
             f"median {se['sd_over_se']['median']:.1f} [IQR {se['sd_over_se']['iqr'][0]:.1f}–{se['sd_over_se']['iqr'][1]:.1f}], "
             f"pooled {se['pooled_sd_over_median_se']:.1f}; {se['precursor_levels']} precursor-levels, replicate SD median "
             f"{se['replicate_sd']['median']:.3f}, SE median {se['reported_se']['median']:.3f}"
             if se["precursor_levels"] else "— (no precursor with a ratio in all 3 runs of a level)"],
            [f"`{name}`", "heavy channels not quantifiable",
             f"{ov['heavy_not_quantifiable']} of {ov['heavy_identified']} (light {ov['light_not_quantifiable']} of "
             f"{ov['light_identified']}); by level " + ", ".join(
                 f"{k}: {v['not_quantifiable']} of {v['heavy']}" for k, v in ov["heavy_not_quantifiable_by_level"].items())
             + f"; heavy M+0 {ov['heavy_m0_ppm_from_light_m4']['median']:.1f} ppm from the light M+4 (range "
             f"{ov['heavy_m0_ppm_from_light_m4']['range'][0]:.1f}–{ov['heavy_m0_ppm_from_light_m4']['range'][1]:.1f})"],
            [f"`{name}`", "light M+3 on the heavy M−1, were it not modelled (heavy channels with both quantities)",
             f"{load['with_both_quantities']} channels; above {load['limit']}: {load['above_limit']['heavy']}, of them "
             f"{load['above_limit']['not_quantifiable']} not quantifiable; at or below: {load['at_or_below_limit']['heavy']}, "
             f"of them {load['at_or_below_limit']['not_quantifiable']}"],
            [f"`{name}`", "the same at the design's ratio, every heavy channel",
             f"above {load['limit']}: {nom['above_limit']['not_quantifiable']} of {nom['above_limit']['heavy']} not "
             f"quantifiable; at or below: {nom['at_or_below_limit']['not_quantifiable']} of {nom['at_or_below_limit']['heavy']}"],
            [f"`{name}`", "elution groups: gap that joins features",
             f"{fmt(g.get('gap_s'))} s = peak width from SD {fmt(g.get('peak_sd_s'))} s + 3·√2 × alignment SD "
             f"{fmt(g.get('alignment_sd_s'))} s; {fmt(g.get('linear_anchors_per_run'))} linear anchors per run"],
            [f"`{name}`", "elution groups holding separate peaks of one run",
             f"{m.get('groups_holding_separate_peaks')} of {g['groups']} groups ({m.get('group_runs_holding_separate_peaks')} "
             f"group-runs; matches more than {fmt(m.get('split_s'))} s apart), {m.get('groups_holding_separate_peaks_of_different_sites')} "
             f"of them of different sites; {g['groups_with_several_site_candidates']} group with several site candidates"],
            [f"`{name}`", "cross-link apexes against the reference run, robust line per run",
             f"residual robust SD {', '.join(f'{x:.0f}' for x in sds)} s (8 runs)"],
            [f"`{name}`", "entrapment among quantified values",
             f"{ent['accepted_entrapment']} of {ent['accepted']} accepted values, {ent['residue_pairs_entrapment']} of "
             f"{ent['residue_pairs']} residue pairs with an accepted value"],
            [f"`{name}`", f"at a residue-pair q ≤ {cmp_['xl_fdr']:g} instead of 0.1",
             f"{cmp_['residue_pairs_accepted']} of {q['residue_pairs_accepted']} residue pairs with an accepted value, "
             f"{cmp_['accepted_values']} values, {cmp_['ratios_accepted']} of {q['ratios']['accepted']} ratios"],
        ]
    return table(["arm", "check", "result"], ["left", "left", "left"], rows)


def xlq_label_per_run(data):
    """Residue pairs per run of the labelled design, by mixing level, next to the paper's unique
    cross-links per run (whose FDR the paper does not report)."""
    d = data["xl_quant_label_fischer_andes"]
    rows = []
    for name, a in d["arms"].items():
        q = a["quantification"]
        tag = f"`{name}`" + (" (tuned)" if name.startswith("Liso") else "")
        for what, key in (("with an accepted value", "residue_pairs_accepted_per_run"),
                          ("with an accepted ratio", "residue_pairs_with_accepted_ratio_per_run")):
            rows.append([tag, what, *(", ".join(str(v) for v in q[key][k].values()) for k, _ in XLQ_LABEL_LEVELS),
                         fmt(q["residue_pairs_accepted"] if key == "residue_pairs_accepted_per_run"
                             else q["residue_pairs_with_accepted_ratio"])])
    pub = d["published"]
    rows.append(["paper (Xi, FDR not reported)", "unique cross-links",
                 *(", ".join(str(v) for v in pub["unique_cross_links_per_level"][k]) for k, _ in XLQ_LABEL_LEVELS),
                 fmt(pub["unique_cross_links"])])
    header = ["arm", "residue pairs", *(f"d0:d4 {lab}, runs I, II, III" for _, lab in XLQ_LABEL_LEVELS), "all runs"]
    return table(header, ["left", "left", "right", "right", "right", "right"], rows)


def ratio_verdict(seeds, lower_is_better):
    """The verdict rule of methods.md for a ratio andes / tool, at the end of the seed range nearest 1."""
    low, high = seeds
    if low <= 1 <= high:
        return "🟡 on par"
    nearest = high if high < 1 else low
    size = max(nearest, 1 / nearest)
    if size < 1.1:
        return "🟡 on par"
    word = "ahead" if (nearest < 1) == lower_is_better else "behind"
    return f"{'🟢' if word == 'ahead' else '🔴'} {'well ' if size >= 1.5 else ''}{word}"


TMT_MEASURES = {"error": "ratio error", "found": "changed proteins found", "quantified": "protein values"}


def tmt_against(data, tool):
    """TMT known ratios, andes over one tool: one row per block of results/tmt_ratios.json and the pooled ratio."""
    d = data["tmt_ratios"]
    rows = []
    for name, over in [*((b["name"], b["andes_over"]) for b in d["blocks"]), ("**all 16 sets**", d["pooled"])]:
        cells, verdicts = [], []
        for m in TMT_MEASURES:
            v = over[tool][m]
            cells.append(f"{v['ratio']:.3f} ({v['interval'][0]:.3f}–{v['interval'][1]:.3f})")
            verdicts.append(ratio_verdict(v["seeds"], m == "error"))
        rows.append([name, *cells, " / ".join(verdicts)])
    header = ["set", *(f"{t}, andes / {tool}" for t in TMT_MEASURES.values()), "verdict: error / found / values"]
    return table(header, ["left", "right", "right", "right", "left"], rows)


def tmt_values(data):
    """TMT known ratios: the values of every tool on its own proteins; andes as the range over its seeds."""
    d = data["tmt_ratios"]
    rows = []
    for b in d["blocks"]:
        tools = b["tools"]
        seeds = [tools[s] for s in d["seeds"]]

        def three(key, spec=""):
            low, high = (f(t[key] for t in seeds) for f in (min, max))
            own = fmt(low, spec) if fmt(low, spec) == fmt(high, spec) else f"{fmt(low, spec)}–{fmt(high, spec)}"
            return " / ".join([own, *(fmt(tools[t][key], spec) for t in ("FragPipe", "MaxQuant"))])

        rows.append([b["name"], three("quantified"), three("error", ".3f"), three("kept", ".2f")])
    header = ["set", "protein values", "ratio error, own proteins", "share of the true ratio kept"]
    return table(header, ["left", "right", "right", "right"], rows)


TABLES = {
    "tmt-ratios-fragpipe": lambda d: tmt_against(d, "FragPipe"),
    "tmt-ratios-maxquant": lambda d: tmt_against(d, "MaxQuant"),
    "tmt-ratios-values": tmt_values,
    "identification-summary": lambda d: summary(d, "identification"),
    "quantification-summary": lambda d: summary(d, "quantification"),
    "opt-in": opt_in,
    "engines-psms": engines_psms,
    "engines-cost": engines_cost,
    "proteobench-qexactive": lambda d: leaderboard(d, "QExactive"),
    "proteobench-astral": lambda d: leaderboard(d, "Astral"),
    "proteobench-plotted": proteobench_plotted,
    "xl-quant-hsa-dilution": xlq_dilution,
    "xl-quant-hsa-andes": lambda d: xlq_andes_dilution(d, "own"),
    "xl-quant-hsa-andes-common": lambda d: xlq_andes_dilution(d, "common"),
    "xl-quant-hsa-andes-steps": xlq_andes_steps,
    "xl-quant-hsa-andes-spread": xlq_andes_spread,
    "xl-quant-loading-steps": xlq_loading_steps,
    "xl-quant-loading-runs": xlq_loading_runs,
    "xl-quant-loading-identities": xlq_loading_identities,
    "xl-quant-loading-same-peak": xlq_loading_same_peak,
    "xl-quant-loading-contrast": xlq_loading_contrasts,
    "xl-quant-hsa-contrast": xlq_hsa_contrasts,
    "xl-quant-hsa-andes-against-top": lambda d: xlq_andes_against(d, "0.9"),
    "xl-quant-hsa-andes-identified": xlq_andes_identified,
    "xl-quant-hsa-missing": xlq_missing_by_level,
    "xl-quant-hsa-curve": xlq_curve,
    "xl-quant-hsa-same-peak": xlq_same_peak,
    "xl-quant-hsa-same-peak-against": xlq_same_peak_against,
    "xl-quant-hsa-andes-depth": xlq_andes_depth,
    "xl-quant-hsa-andes-run": xlq_andes_run,
    "xl-quant-clasen-andes": xlq_andes_clasen,
    "xl-quant-linker-reported": lambda d: xlq_linker_reported(d, "transfer_linkers_matzinger", "DSBU"),
    "xl-quant-linker-runs": lambda d: xlq_linker_runs(d, "transfer_linkers_matzinger", "andes"),
    "xl-quant-linker-calibration": lambda d: xlq_linker_calibration(d, "transfer_linkers_matzinger", "DSBU"),
    "xl-quant-cdi-reported": lambda d: xlq_linker_reported(d, "transfer_cdi_matzinger", "CDI"),
    "xl-quant-cdi-runs": lambda d: xlq_linker_runs(d, "transfer_cdi_matzinger", "andes"),
    "xl-quant-cdi-calibration": lambda d: xlq_linker_calibration(d, "transfer_cdi_matzinger", "CDI"),
    "xl-quant-libraries-reported": xlq_libraries_reported,
    "xl-quant-libraries-calibration": xlq_libraries_calibration,
    "xl-quant-libraries-runs": xlq_libraries_runs,
    "xl-quant-hsa-replicates-andes": xlq_andes_replicates,
    "xl-quant-hsa-replicates-offsets": xlq_andes_replicate_offsets,
    "xl-quant-hsa-injections": xlq_injections,
    "xl-quant-hsa-replicates": xlq_replicates,
    "xl-quant-hsa-document": xlq_document,
    "xl-rescore-main": lambda d: xlr_runs(d, "main"),
    "xl-rescore-heldout": lambda d: xlr_runs(d, "heldout"),
    "xl-rescore-spread": xlr_spread,
    "xl-rescore-cost": xlr_cost,
    "xl-rescore-inter-ambiguous": xlr_ia,
    "xl-rescore-variants": xlr_variants,
    "xl-frag-main": lambda d: xlf_runs(d, "main"),
    "xl-frag-heldout": lambda d: xlf_runs(d, "heldout"),
    "xl-frag-kinds": xlf_kinds,
    "xl-frag-rule": xlf_rule,
    "xl-quant-label-runs": xlq_label_runs,
    "xl-quant-label-identification": xlq_label_identification,
    "xl-quant-label-ratios": xlq_label_ratios,
    "xl-quant-label-per-run": xlq_label_per_run,
    "xl-quant-label-channels": xlq_label_channels,
    "xl-quant-label-checks": xlq_label_checks,
}


def mid(v):
    if not isinstance(v, list):
        return v
    m = (v[0] + v[1]) / 2
    return int(m) if m == int(m) else m


def site_json(data):
    e = data["identification"]["engines"]
    sets = e["datasets"]
    andes = next(t for t in e["tools"] if t["id"] == "andes")
    out = {
        "_provenance": "Generated by docs/benchmarks/render.py from docs/benchmarks/results/*.json; do not edit. "
                       + e["_note"],
        "andes_commit": andes["build"],
        "andes_date": andes["date"],
        "datasets": [d["chart"] for d in sets],
        "psms": {t["name"]: [mid(t["values"].get(d["id"], {}).get("psms")) for d in sets] for t in e["tools"]},
    }
    for key, name in (("wall", "wall_s"), ("cpu", "cpu_s"), ("mem", "peak_gb")):
        cost = {}
        for t in e["tools"]:
            vals = []
            for d in sets:
                v = t["values"].get(d["id"], {})
                same = v.get("host", t["host"]) == "vm"
                vals.append(mid(v[key]) if key in v and same else None)
            if any(x is not None for x in vals):
                cost[t["name"]] = vals
        out[name] = cost
    out["wall_note"] = ("Bars: midpoint of a reported range; cost only where both engines ran on the benchmark VM "
                        "(andes UPS1 was measured on another host and is left out). "
                        f"andes cost is from build {andes['cost_build']}, its PSM counts from {andes['build']}.")
    out.update({k: v for k, v in data["figures"].items() if not k.startswith("_")})
    rows = data["opt_in"]["rows"]
    chim = [r for r in rows if "chart" in r]
    out["opt_in"] = {
        "_note": data["opt_in"]["_provenance"],
        "labels": ["default"] + [r["chart"] for r in chim],
        "psms_lo": [chim[0]["without"]["psms"][0]] + [r["andes"]["psms"][0] for r in chim],
        "psms_hi": [chim[0]["without"]["psms"][1]] + [r["andes"]["psms"][1] for r in chim],
    }
    out["quant_accuracy"] = {"_note": data["proteobench"]["_provenance"]}
    for module, m in data["proteobench"]["modules"].items():
        out["quant_accuracy"][module] = [[r["plot"], r["precursors"], r["eps"], 1 if r.get("andes") else 0]
                                         for r in m["rows"] if "plot" in r]
    return json.dumps(out, ensure_ascii=False, indent=1) + "\n"


def render_page(text, data, seen):
    def repl(m):
        tid = m.group("id")
        if tid not in TABLES:
            raise SystemExit(f"unknown generated table id '{tid}'")
        seen.add(tid)
        return m.group(1) + TABLES[tid](data) + m.group(4)

    return BLOCK.sub(repl, text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="write nothing; exit 1 if any copy differs from the JSON")
    args = ap.parse_args()
    data = load()
    stale, seen = [], set()
    outputs = {p: render_page(p.read_text(encoding="utf-8"), data, seen) for p in PAGES}
    outputs[SITE_JSON] = site_json(data)
    missing = set(TABLES) - seen
    if missing:
        raise SystemExit(f"tables with no markers in any page: {', '.join(sorted(missing))}")
    for path, new in outputs.items():
        old = path.read_text(encoding="utf-8") if path.exists() else ""
        if old != new:
            stale.append(path.relative_to(ROOT).as_posix())
            if not args.check:
                path.write_text(new, encoding="utf-8")
    if args.check:
        if stale:
            print("out of date with docs/benchmarks/results (run docs/benchmarks/render.py):", *stale, sep="\n  ")
            sys.exit(1)
        print(f"{len(outputs)} files match docs/benchmarks/results")
    else:
        print("rewrote:", *stale, sep="\n  ") if stale else print("nothing to rewrite")


if __name__ == "__main__":
    main()
