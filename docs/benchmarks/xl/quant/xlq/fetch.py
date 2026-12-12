"""Download the inputs of the cross-link quantification benchmark into a data directory.

    python3 -m xlq.fetch $XLBENCH_DATA [--only hsa_dilution,hsa_replicates] [--references-only]

Raw files go to raw/, FASTAs to db/ and the published reference outputs to ref/, next to the files
of docs/benchmarks/xl/fetch.py (the false-transfer designs reuse its raws, FASTAs and truth tables;
run that script first for them). Large files are fetched in parallel ranges by the same code.

A raw file with a `sha1` in datasets.json (the checksum of the PRIDE file listing) is checked
after its download, and a file already in place is checked too. One that does not match is
deleted and fetched again; after three attempts it is an error that names the file, so that a
truncated or damaged download is not searched.
"""
import argparse
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

from .design import HERE, XL, load


def _xl_fetch():
    spec = importlib.util.spec_from_file_location("xl_fetch", XL / "fetch.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha1(path):
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def small(url, dest):
    if dest.exists():
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".tmp")
    subprocess.run(["curl", "-sS", "-fL", "--retry", "4", "-o", str(tmp), url], check=True)
    tmp.rename(dest)


ATTEMPTS = 3


def fetch_checked(xl_fetch, url, raw, expected_sha1):
    """Fetch `url` to `raw` and check it against `expected_sha1`. A file that does not match is
    deleted and fetched again, up to ATTEMPTS times: the server now and then answers a request
    for the size with a short page instead of the file's headers, and the download is then that
    page's length. After the last attempt a mismatch is an error."""
    for attempt in range(ATTEMPTS):
        xl_fetch.fetch_large(url, str(raw))
        if not expected_sha1 or sha1(raw) == expected_sha1:
            return
        print(f"{raw}: SHA-1 differs from the one PRIDE lists (attempt {attempt + 1} of {ATTEMPTS}, "
              f"{raw.stat().st_size} bytes)", file=sys.stderr, flush=True)
        raw.unlink()
    sys.exit(f"{raw}: SHA-1 differs from the one PRIDE lists ({expected_sha1}) after {ATTEMPTS} attempts")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("data")
    ap.add_argument("--only", help="comma-separated dataset names")
    ap.add_argument("--references-only", action="store_true", help="FASTAs and published outputs, no raw files")
    a = ap.parse_args(argv)
    data = Path(a.data)
    names = [d["name"] for d in json.loads((HERE / "datasets.json").read_text(encoding="utf-8"))]
    if a.only:
        wanted = [n for n in a.only.split(",") if n]
        unknown = [n for n in wanted if n not in names]
        if unknown:
            ap.error(f"--only: unknown dataset(s) {', '.join(unknown)}; known: {', '.join(names)}")
        names = [n for n in names if n in wanted]
    xl_fetch = None if a.references_only else _xl_fetch()
    for name in names:
        d = load(name)
        if d["fasta"].get("url"):
            small(d["fasta"]["url"], data / d["fasta"]["file"])
        for entry in d.get("published", {}).values():
            if isinstance(entry, dict) and "url" in entry and "file" in entry:
                small(entry["url"], data / entry["file"])
        if a.references_only:
            continue
        (data / "raw").mkdir(parents=True, exist_ok=True)
        for r in d["runs"]:
            raw = data / "raw" / (r.get("raw") or Path(r["url"]).name)
            fetch_checked(xl_fetch, r["url"], raw, r.get("sha1"))


if __name__ == "__main__":
    main()
