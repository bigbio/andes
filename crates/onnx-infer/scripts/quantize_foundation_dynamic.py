#!/usr/bin/env python3
"""Create a Foundation artifact with per-channel int8 dynamic weight quantization."""
from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from onnxruntime.quantization import QuantType, quantize_dynamic


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()

    source = args.source.resolve()
    destination = args.destination.resolve()
    if destination.exists():
        raise SystemExit(f"destination already exists: {destination}")
    destination.mkdir(parents=True)
    quantize_dynamic(
        model_input=str(source / "model.onnx"),
        model_output=str(destination / "model.onnx"),
        op_types_to_quantize=["MatMul", "Gemm"],
        per_channel=True,
        weight_type=QuantType.QInt8,
        reduce_range=False,
    )
    for name in ("manifest.json", "instrument_contexts.tsv"):
        shutil.copy2(source / name, destination / name)
    shutil.copytree(source / "expected", destination / "expected")
    print(destination)


if __name__ == "__main__":
    main()
