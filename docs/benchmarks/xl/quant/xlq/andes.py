"""Run andes on one dataset of datasets.json and write its cross-link quantities.

    python3 -m xlq.andes --dataset hsa_dilution --data $XLBENCH_DATA --andes /path/to/andes --tag mytag

Three steps, each with its wall time, CPU time and peak resident memory in `run.json`:

1. `andes --xl` on all runs of the dataset in one process (the linker and its sites are the
   dataset's `search.xl`);
2. `andes cohort xl-fdr` on that search's table: the q-values of all runs together, after
   rescoring;
3. `andes --xl --lfq --mbr --xl-cohort-fdr`: the same search with quantification of the
   cross-links that step 2 accepts at the dataset's `search.xl_fdr`.

A dataset's `search.transfer_fdr` is passed to step 3 as `--quant-transfer-fdr`, so that the
threshold of the reported transfers is in the recorded command. `search.transfer_fdr_sweep`
adds one more quantification step per threshold (`quant_t<threshold>`, writing
`quant_t<threshold>.xl.features.parquet`): acceptance and the claims of one peak by two
elution groups depend on the threshold, so the values reported at a threshold come only from a
run at that threshold.

`--group` runs the runs of one group of a replicates design as an experiment of its own: the
groups of `hsa_replicates` are two series of ten runs and 31 GB each, and nothing is transferred
between them when they are run apart.

The outputs go to `$XLBENCH_DATA/results/<tag>/<dataset>/`; the feature table that
`xlq.evaluate` reads is `quant.xl.features.parquet` there. `run.json` also records the date, the
commit of the checkout this script is in (`--commit` names another one, for a binary built
elsewhere), the host and the SHA-256 of the binary and of the feature table. Thermo .raw input
needs an andes built with `--features thermo` and the .NET 8 runtime (DOTNET_ROOT).
"""
import argparse
import datetime
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

from . import design


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def checkout_commit():
    """The short commit of the checkout this file is in, with `+changes` when files differ from
    it; None outside a git checkout."""
    def git(*args):
        return subprocess.run(["git", "-C", str(design.HERE), *args], capture_output=True, text=True)
    head = git("rev-parse", "--short=8", "HEAD")
    if head.returncode != 0:
        return None
    dirty = git("status", "--porcelain", "--untracked-files=no").stdout.strip()
    return head.stdout.strip() + ("+changes" if dirty else "")


def host():
    """CPU model, logical cores, memory and operating system of this machine."""
    cpu, memory_gb = platform.processor() or platform.machine(), None
    try:
        for line in Path("/proc/cpuinfo").read_text(encoding="utf-8").splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
        for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
            if line.startswith("MemTotal"):
                memory_gb = round(int(line.split()[1]) / 2**20, 1)
                break
    except OSError:
        pass
    return {"cpu": cpu, "logical_cores": os.cpu_count(), "memory_gb": memory_gb,
            "os": f"{platform.system()} {platform.release()}"}


def write_samples_sdrf(path, runs, raws, sample_by):
    """An SDRF that names the sample of each run: the runs whose datasets.json entry has one
    value of the field `sample_by` share a `source name`, so that andes holds the transfer
    competition of their quantification together. A run without the field is a sample of its
    own."""
    lines = ["source name\tcomment[label]\tcomment[data file]"]
    for r, raw in zip(runs, raws):
        sample = r.get(sample_by)
        name = f"{sample_by}={sample}" if sample is not None else f"run={r['run']}"
        lines.append(f"{name}\tlabel free sample\t{Path(raw).name}")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_measured(cmd, log):
    """Run cmd with its output in the file `log`; return its exit code, wall time, CPU time
    (user + system) and peak resident memory. Without `os.wait4` (Windows) the CPU time and
    memory are not measured and are null."""
    t = time.time()
    with open(log, "w") as out:
        if not hasattr(os, "wait4"):
            code = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT).returncode
            return {"exit": code, "wall_s": round(time.time() - t, 1), "cpu_s": None, "max_rss_mb": None}
        p = subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT)
        _, status, ru = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
    rss_bytes = ru.ru_maxrss if sys.platform == "darwin" else ru.ru_maxrss * 1024
    return {"exit": p.returncode, "wall_s": round(time.time() - t, 1),
            "cpu_s": round(ru.ru_utime + ru.ru_stime, 1), "max_rss_mb": round(rss_bytes / 2**20, 1)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--data", required=True, help="the benchmark data directory ($XLBENCH_DATA)")
    ap.add_argument("--andes", required=True, help="the andes binary")
    ap.add_argument("--tag", required=True, help="name of this result under <data>/results/")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--manifest", default=str(design.HERE / "datasets.json"))
    ap.add_argument("--commit", help="the commit the binary was built from [default: this checkout's]")
    ap.add_argument("--group", help="only the runs of this group of the design, as its own experiment; "
                                    "the outputs then go to <dataset>_<group>")
    ap.add_argument("extra", nargs="*", help="further arguments of the quantification step, after --")
    a = ap.parse_args(argv)
    if not (Path(a.andes).is_file() and os.access(a.andes, os.X_OK)):
        sys.exit(f"--andes {a.andes}: not an executable file")

    dataset = design.load(a.dataset, a.manifest)
    search = dataset.get("search")
    if search is None:
        sys.exit(f"{a.dataset}: datasets.json gives it no `search` settings")
    data = Path(a.data)
    runs = [r for r in dataset["runs"] if a.group is None or r.get("group") == a.group]
    if not runs:
        sys.exit(f"{a.dataset}: no run of group {a.group!r}")
    out = data / "results" / a.tag / (a.dataset if a.group is None else f"{a.dataset}_{a.group}")
    out.mkdir(parents=True, exist_ok=True)
    raws = [data / "raw" / (r.get("raw") or f"{r['run']}.raw") for r in runs]
    missing = [str(p) for p in raws if not p.exists()]
    if missing:
        sys.exit(f"{a.dataset}: {len(missing)} raw files are missing, e.g. {missing[0]}; run xlq.fetch")
    spectra = [arg for p in raws for arg in ("--spectrum", str(p))]
    common = [a.andes, *spectra, "--database", str(data / dataset["fasta"]["file"]),
              "--xl", search["xl"], "--threads", str(a.threads)]
    quant = [*common, "--lfq", "--mbr", "--xl-fdr", str(search["xl_fdr"]), "--xl-cohort-fdr", str(out / "cohort")]
    if search.get("sample_by"):
        sdrf = out / "samples.sdrf.tsv"
        write_samples_sdrf(sdrf, runs, raws, search["sample_by"])
        quant += ["--sdrf", str(sdrf)]

    def threshold(t):
        return [] if t is None else ["--quant-transfer-fdr", f"{t:g}"]

    steps = [
        ("search", [*common, "--output-pin", str(out / "search.pin")]),
        ("fdr", [a.andes, "cohort", "xl-fdr", str(out / "search.xl.tsv"), "--output", str(out / "cohort")]),
        ("quant", [*quant, *threshold(search.get("transfer_fdr")), "--output-pin", str(out / "quant.pin"), *a.extra]),
    ]
    steps += [(f"quant_t{t:g}", [*quant, *threshold(t), "--output-pin", str(out / f"quant_t{t:g}.pin"), *a.extra])
              for t in search.get("transfer_fdr_sweep", [])]
    version = subprocess.run([a.andes, "--version"], capture_output=True, text=True).stdout.strip()
    record = {"dataset": a.dataset, "group": a.group, "andes": version, "commit": a.commit or checkout_commit(),
              "binary_sha256": sha256(a.andes),
              "date": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d"),
              "threads": a.threads, "host": host(), "runs": len(raws), "steps": {}}
    for name, cmd in steps:
        usage = run_measured(cmd, out / f"{name}.log")
        relative = [str(c).replace(str(data), "$XLBENCH_DATA") for c in cmd[1:]]
        record["steps"][name] = dict(usage, command="andes " + " ".join(relative))
        print(name, json.dumps(usage), file=sys.stderr, flush=True)
        (out / "run.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
        if usage["exit"] != 0:
            sys.exit(f"{name} failed with exit code {usage['exit']}; see {out / (name + '.log')}")
    features = out / "quant.xl.features.parquet"
    record["features_sha256"] = sha256(features)
    for t in search.get("transfer_fdr_sweep", []):
        record.setdefault("sweep_features_sha256", {})[f"{t:g}"] = sha256(out / f"quant_t{t:g}.xl.features.parquet")
    (out / "run.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(features)


if __name__ == "__main__":
    main()
