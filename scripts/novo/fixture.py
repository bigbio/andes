"""Build the small decoder fixture the Rust scorer is tested against.

The fixture is a deliberately tiny, untrained model: it pins that Rust and PyTorch read the same
graph the same way, not that the decoder is any good. Weights come from a fixed seed, so rerunning
this script reproduces the committed files byte for byte on the same torch release.

    python scripts/novo/fixture.py

writes encoder.onnx, decoder.onnx, manifest.json and reference.json into
crates/onnx-infer/fixtures/novo/. `refcheck.py` builds the same kind of reference for a trained
model, so both are read by the same Rust code.
"""

import json
from pathlib import Path

import torch

import export
import model
import vocab

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "crates" / "onnx-infer" / "fixtures" / "novo"
SEED = 11
PEAKS = 24
CONFIDENCE = [(0.0, 0.0), (1.0, 1.0)]

CASES = [
    ("PEPTLDEK", 2),
    ("AC[UNIMOD:4]DEFGHK", 3),
    ("M[UNIMOD:35]NVSHK[UNIMOD:737]", 2),
]


def small() -> model.Config:
    """A model small enough to commit: the shapes of the real one, a fraction of its width."""
    return model.Config(dim=32, heads=2, ff=64, enc_layers=1, dec_layers=1)


def spectrum(g: torch.Generator, peaks: int) -> dict[str, torch.Tensor]:
    """One peak list of `peaks` peaks, with no padding."""
    return {
        "mz": torch.rand(1, peaks, generator=g) * 1400 + 120,
        "intensity": torch.rand(1, peaks, generator=g),
        "pad": torch.zeros(1, peaks, dtype=torch.bool),
    }


def parts(logp: torch.Tensor, tokens: torch.Tensor) -> dict[str, float]:
    """Total, mean and minimum per-token log-probability of one scored peptide."""
    lengths = torch.tensor([tokens.shape[1]])
    per = model.token_logprobs(logp, tokens, lengths)[0]
    return {
        "total": float(per.sum()),
        "mean": float(per.mean()),
        "min": float(per.min()),
    }


def reference(
    net: model.Novo, cases: list[tuple[str, int]], peaks: int, seed: int
) -> dict:
    """Score every case against its own spectrum and against the shared comparison spectrum."""
    g = torch.Generator().manual_seed(seed + 1)
    against = spectrum(g, peaks)
    rows = []
    with torch.no_grad():
        other = net.encode(against["mz"], against["intensity"], against["pad"])
        for proforma, charge in cases:
            ids = vocab.tokenise(proforma)
            if ids is None:
                raise ValueError(f"the case {proforma} is not scoreable")
            tokens = torch.tensor([ids], dtype=torch.long)
            own = spectrum(g, peaks)
            mass = torch.tensor([float(sum(ids) % 900 + 700)])
            chg = torch.tensor([charge])
            memory = net.encode(own["mz"], own["intensity"], own["pad"])
            mine = parts(net.decode(memory, own["pad"], mass, chg, tokens), tokens)
            theirs = parts(net.decode(other, against["pad"], mass, chg, tokens), tokens)
            rows.append(
                {
                    "proforma": proforma,
                    "tokens": ids,
                    "mass": float(mass[0]),
                    "charge": charge,
                    "mz": own["mz"][0].tolist(),
                    "intensity": own["intensity"][0].tolist(),
                    "own": mine,
                    "against": theirs,
                    "gain": {k: mine[k] - theirs[k] for k in mine},
                }
            )
    return {
        "against": {
            "mz": against["mz"][0].tolist(),
            "intensity": against["intensity"][0].tolist(),
        },
        "cases": rows,
    }


def main() -> None:
    torch.manual_seed(SEED)
    net = model.Novo(small())
    net.eval()
    manifest = export.export(net, OUT, CONFIDENCE)
    (OUT / "reference.json").write_text(
        json.dumps(reference(net, CASES, PEAKS, SEED), indent=1) + "\n"
    )
    print(
        json.dumps(
            {
                "parameters": model.parameters(net),
                "vocabulary": vocab.size(),
                "fixture_drift": manifest["fixture_drift"],
            }
        )
    )


if __name__ == "__main__":
    main()
