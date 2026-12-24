"""Token vocabulary for the de novo decoder, read from the file the Rust crate also reads."""

import re
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VOCAB = ROOT / "crates" / "onnx-infer" / "src" / "novo" / "vocab.tsv"
DELTAS = VOCAB.with_name("deltas.tsv")
MAX_TOKENS = 40
PAD, BOS, EOS = 0, 1, 2
OTHER = "<dother>"
MOD = re.compile(r"\[UNIMOD:(\d+)\]")


@lru_cache(maxsize=1)
def table(path: Path = VOCAB) -> dict[str, int]:
    """Token string to id, ids following the row order of the vocabulary file."""
    lines = Path(path).read_text().splitlines()[1:]
    return {line.split("\t")[0]: i for i, line in enumerate(lines)}


@lru_cache(maxsize=1)
def deltas(path: Path = DELTAS) -> dict[int, int]:
    """Unimod id to its integer-dalton shift."""
    lines = Path(path).read_text().splitlines()[1:]
    return {int(a): int(b) for a, b in (line.split("\t") for line in lines)}


def delta_token(unimod: int) -> int | None:
    """Id of the delta-mass token of a modification, or None when Unimod does not list it.

    A shift the dense bins do not reach falls back to the shared `<dother>` token.
    """
    shift = deltas().get(unimod)
    if shift is None:
        return None
    ids = table()
    return ids.get(f"<d{shift:+d}>", ids[OTHER])


def size() -> int:
    return len(table())


def parse(proforma: str) -> tuple[list[int], list[tuple[str, list[int]]], list[int]] | None:
    """Split a ProForma string into N-terminal mods, residues with their mods and C-terminal mods."""
    nterm: list[int] = []
    cterm: list[int] = []
    residues: list[tuple[str, list[int]]] = []
    i = 0
    while proforma.startswith("[", i):
        m = MOD.match(proforma, i)
        if not m:
            return None
        nterm.append(int(m.group(1)))
        i = m.end()
    if nterm:
        if proforma[i : i + 1] != "-":
            return None
        i += 1
    while i < len(proforma):
        c = proforma[i]
        if c == "[":
            m = MOD.match(proforma, i)
            if not m or not residues:
                return None
            residues[-1][1].append(int(m.group(1)))
            i = m.end()
        elif c == "-":
            i += 1
            while i < len(proforma):
                m = MOD.match(proforma, i)
                if not m:
                    return None
                cterm.append(int(m.group(1)))
                i = m.end()
        elif c.isascii() and c.isupper():
            residues.append((c, []))
            i += 1
        else:
            return None
    return (nterm, residues, cterm) if residues else None


def tokenise(proforma: str) -> list[int] | None:
    """Token ids of a peptidoform, or None when it cannot be scored.

    A modification without its own token becomes a delta-mass token, after its residue (first,
    for an N-terminal one). None means more than 40 tokens, a modification Unimod does not list,
    a C-terminal modification, two N-terminal modifications or two modifications on one residue.
    """
    parsed = parse(proforma)
    if parsed is None:
        return None
    nterm, residues, cterm = parsed
    if cterm or len(nterm) > 1:
        return None
    ids = table()
    out: list[int] = []
    if nterm:
        known = ids.get(f"[UNIMOD:{nterm[0]}]-")
        shifted = known if known is not None else delta_token(nterm[0])
        if shifted is None:
            return None
        out.append(shifted)
    for residue, mods in residues:
        residue = "L" if residue == "I" else residue
        if len(mods) > 1:
            return None
        if residue not in ids:
            return None
        known = ids.get(f"{residue}[UNIMOD:{mods[0]}]") if mods else ids[residue]
        if known is not None:
            out.append(known)
            continue
        shifted = delta_token(mods[0])
        if shifted is None:
            return None
        out.extend([ids[residue], shifted])
    return out if len(out) <= MAX_TOKENS else None


def tokens(proforma: str) -> list[str] | None:
    """Token strings of a peptidoform, for tests and logs."""
    ids = tokenise(proforma)
    if ids is None:
        return None
    names = {v: k for k, v in table().items()}
    return [names[i] for i in ids]
