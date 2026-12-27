#!/usr/bin/env python3
"""Every checkpoint is read as tensors and plain containers: `torch.load` unpickles arbitrary code
unless `weights_only=True` is passed. Reads the sources, so torch is not needed."""

import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FOLDERS = ("scripts", "crates/onnx-infer/scripts")


def unsafe_loads(path: Path) -> list:
    """Line numbers of the `torch.load` calls of `path` that do not pass `weights_only=True`."""
    found = []
    for node in ast.walk(ast.parse(path.read_text(), str(path))):
        if not (isinstance(node, ast.Call) and ast.unparse(node.func) == "torch.load"):
            continue
        safe = any(
            k.arg == "weights_only" and isinstance(k.value, ast.Constant) and k.value.value is True
            for k in node.keywords
        )
        if not safe:
            found.append(node.lineno)
    return found


class Checkpoints(unittest.TestCase):
    def test_torch_load_reads_weights_only(self):
        files = [p for folder in FOLDERS for p in sorted((ROOT / folder).rglob("*.py"))]
        self.assertTrue(files)
        bad = [f"{p.relative_to(ROOT)}:{n}" for p in files for n in unsafe_loads(p)]
        self.assertEqual(bad, [])


if __name__ == "__main__":
    unittest.main()
