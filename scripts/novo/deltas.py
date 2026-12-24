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
CORRECTIONS = ROOT / "resources" / "unimod_corrections.tsv"
ATOMS = {"H": 1.00782503223, "C": 12.0, "N": 14.00307400443, "O": 15.99491461957,
         "S": 31.9720711744, "P": 30.97376199842, "Si": 27.97692653465}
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


def composition_mass(text: str) -> float | None:
    """Monoisotopic mass of a UNIMOD composition, or None when an atom has no mass here."""
    total = 0.0
    for token in text.split():
        symbol, _, count = token.partition("(")
        if symbol not in ATOMS:
            return None
        total += ATOMS[symbol] * (int(count.rstrip(")")) if count else 1)
    return total


def read_corrections(path: Path = CORRECTIONS) -> dict[int, float]:
    """Unimod id to the mass of the composition andes uses in place of the bundled one."""
    out: dict[int, float] = {}
    for line in Path(path).read_text().splitlines():
        line = line.split("#")[0].strip()
        fields = line.split("\t")
        if len(fields) < 2 or not fields[0].startswith("UNIMOD:"):
            continue
        mass = composition_mass(fields[1].strip())
        if mass is not None:
            out[int(fields[0].removeprefix("UNIMOD:"))] = mass
    return out


def masses() -> dict[int, float]:
    """The bundled monoisotopic masses with `resources/unimod_corrections.tsv` applied."""
    table = read_obo()
    for ident, mass in read_corrections().items():
        if ident in table:
            table[ident] = mass
    return table


def deltas_text() -> str:
    rows = [f"{i}\t{bin_of(m)}" for i, m in sorted(masses().items())]
    return "id\tbin\n" + "\n".join(rows) + "\n"


def delta_rows() -> list[str]:
    rows = [f"{token(s)}\tdelta\t\t" for s in range(LOW, HIGH + 1)]
    return rows + [f"{OTHER}\tdelta\t\t"]


if __name__ == "__main__":
    DELTAS.write_text(deltas_text())
    kept = [line for line in VOCAB.read_text().splitlines() if "\tdelta\t" not in line]
    VOCAB.write_text("\n".join(kept + delta_rows()) + "\n")
