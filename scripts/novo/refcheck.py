"""Write a PyTorch reference for a trained decoder, for the Rust scorer to be checked against.

`fixture.py` does this for the committed toy model, and `export.py` checks the exported graphs
under onnxruntime. Neither covers the case that matters: the full-size graphs, read by tract, which
is the only backend a default build has. This writes reference.json beside an export, so

    cargo test -p onnx-infer --features tract

against that directory compares the shipped backend with PyTorch at the real width and depth.

    python scripts/novo/refcheck.py --run <training directory> --out <directory of the export>

The spectra are random, with the peak count inference uses (`novo::TOP_PEAKS`): this pins that two
runtimes read one graph the same way, not that the decoder is any good.
"""

import argparse
import json
from pathlib import Path

import torch

import fixture
import model

SEED = 11
PEAKS = model.TOP_PEAKS

CASES = [
    ("PEPTLDEK", 2),
    ("AC[UNIMOD:4]DEFGHK", 3),
    ("M[UNIMOD:35]NVSHK[UNIMOD:737]", 2),
    ("SAMPLERPEPTIDEVHK", 3),
    ("LLDNAAADVVHDS[UNIMOD:21]GSGK", 2),
]


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", required=True, help="training output directory with model.pt")
    p.add_argument("--out", required=True, help="directory holding the exported graphs")
    args = p.parse_args()
    saved = torch.load(Path(args.run) / "model.pt", map_location="cpu", weights_only=True)
    net = model.Novo(model.Config(**saved["config"]))
    net.load_state_dict(saved["state"])
    net.eval()
    ref = fixture.reference(net, CASES, PEAKS, SEED)
    (Path(args.out) / "reference.json").write_text(json.dumps(ref, indent=1) + "\n")
    print(
        json.dumps(
            {
                "parameters": model.parameters(net),
                "cases": len(ref["cases"]),
                "peaks": PEAKS,
            }
        )
    )


if __name__ == "__main__":
    main()
