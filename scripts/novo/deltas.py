"""Delta-mass tokens: Unimod modifications outside the vocabulary, as integer-Da shifts.

A modification the vocabulary has no token for is written as its residue token followed by
one delta-mass token holding the shift rounded to the nearest dalton (an N-terminal one goes
first). The exact mass is left to the scorer, which knows the precursor mass. A shift outside
the token range becomes `<dother>`, one token shared by every such shift: the peptide is still
scored, but the decoder cannot propose a particular shift that far out.
"""

import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OBO = ROOT / "resources" / "unimod.obo"
NOVO = ROOT / "crates" / "onnx-infer" / "src" / "novo"
DELTAS = NOVO / "deltas.tsv"
VOCAB = NOVO / "vocab.tsv"
LOW = -150
HIGH = 500
OTHER = "<dother>"


def bin_of(mass: float) -> int:
    """Nearest dalton, halves rounded up, so Python and Rust agree."""
    return math.floor(mass + 0.5)


def token(shift: int) -> str:
    return f"<d{shift:+d}>"


def read_obo(path: Path = OBO) -> dict[int, float]:
    """Unimod id to monoisotopic delta mass."""
    out: dict[int, float] = {}
    for block in path.read_text().split("[Term]")[1:]:
        ident = re.search(r"^id: UNIMOD:(\d+)", block, re.M)
        mass = re.search(r'delta_mono_mass "([^"]+)"', block)
        if ident and mass:
            out[int(ident.group(1))] = float(mass.group(1))
    return out


def deltas_text() -> str:
    rows = [f"{i}\t{bin_of(m)}" for i, m in sorted(read_obo().items())]
    return "id\tbin\n" + "\n".join(rows) + "\n"


def delta_rows() -> list[str]:
    rows = [f"{token(s)}\tdelta\t\t" for s in range(LOW, HIGH + 1)]
    return rows + [f"{OTHER}\tdelta\t\t"]


if __name__ == "__main__":
    DELTAS.write_text(deltas_text())
    kept = [line for line in VOCAB.read_text().splitlines() if "\tdelta\t" not in line]
    VOCAB.write_text("\n".join(kept + delta_rows()) + "\n")
