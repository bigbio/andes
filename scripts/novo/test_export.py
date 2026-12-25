import json

import numpy as np
import onnxruntime as ort
import pytest
import torch

import export
import model

TINY = model.Config(dim=32, heads=4, ff=64, enc_layers=2, dec_layers=2, dropout=0.0)


def build(tmp_path):
    torch.manual_seed(2)
    net = model.Novo(TINY)
    return net, export.export(net, tmp_path / "m", [(-1.0, 0.1), (-0.2, 0.9)])


def test_export_matches_pytorch_and_writes_manifest(tmp_path):
    _, manifest = build(tmp_path)
    assert manifest["fixture_drift"] < export.TOLERANCE
    saved = json.loads((tmp_path / "m" / "manifest.json").read_text())
    assert saved["confidence"] == [[-1.0, 0.1], [-0.2, 0.9]]
    assert saved["max_tokens"] == 40
    assert len(saved["vocab_sha256"]) == 64


def test_decoder_graph_accepts_other_shapes(tmp_path):
    net, _ = build(tmp_path)
    fx = export.fixture(TINY)
    gx = export.as_graph(fx)
    mz, inten, pad = fx["mz"][:1, :9], fx["intensity"][:1, :9], fx["pad"][:1, :9]
    tokens = fx["tokens"][:1, :3]
    enc = ort.InferenceSession(str(tmp_path / "m" / "encoder.onnx"))
    dec = ort.InferenceSession(str(tmp_path / "m" / "decoder.onnx"))
    mem = enc.run(None, {"mz": mz.numpy(), "intensity": inten.numpy(),
                         "pad": gx["pad"][:1, :9].numpy()})[0]
    got = dec.run(None, {"memory": mem, "pad": gx["pad"][:1, :9].numpy(),
                         "mass": gx["mass"][:1].numpy(), "charge": gx["charge"][:1].numpy(),
                         "tokens": gx["tokens"][:1, :3].numpy()})[0]
    with torch.no_grad():
        want = net(mz, inten, pad, fx["mass"][:1], fx["charge"][:1], tokens).numpy()
    assert got.shape == want.shape and np.abs(got - want).max() < 1e-4


def test_every_graph_input_is_float32(tmp_path):
    """onnx-infer sends float32 tensors only, so an integer input would make a graph unusable."""
    build(tmp_path)
    for name in ("encoder.onnx", "decoder.onnx"):
        session = ort.InferenceSession(str(tmp_path / "m" / name))
        types = {i.name: i.type for i in session.get_inputs()}
        assert set(types.values()) == {"tensor(float)"}, (name, types)


def test_a_disagreeing_graph_is_refused(tmp_path, monkeypatch):
    monkeypatch.setattr(export, "TOLERANCE", -1.0)
    with pytest.raises(ValueError, match="differs"):
        build(tmp_path)
