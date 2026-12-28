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
    names = export.cross_names(TINY.dec_layers)
    encoded = enc.run(None, {"mz": mz.numpy(), "intensity": inten.numpy(),
                             "pad": gx["pad"][:1, :9].numpy()})
    got = dec.run(None, {"pad": gx["pad"][:1, :9].numpy(),
                         "mass": gx["mass"][:1].numpy(), "charge": gx["charge"][:1].numpy(),
                         "tokens": gx["tokens"][:1, :3].numpy(),
                         **dict(zip(names, encoded[1:]))})[0]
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


def test_encoder_returns_the_decoder_cross_attention_of_every_layer(tmp_path):
    """The decoder reads these in place of the memory, so a missing one makes the pair unusable."""
    _, manifest = build(tmp_path)
    assert manifest["cross_layers"] == TINY.dec_layers
    assert manifest["heads"] == TINY.heads
    assert manifest["head_dim"] == TINY.dim // TINY.heads
    names = export.cross_names(TINY.dec_layers)
    assert len(names) == 2 * TINY.dec_layers
    enc = ort.InferenceSession(str(tmp_path / "m" / "encoder.onnx"))
    dec = ort.InferenceSession(str(tmp_path / "m" / "decoder.onnx"))
    assert [o.name for o in enc.get_outputs()] == ["memory", *names]
    assert set(names) <= {i.name for i in dec.get_inputs()}
    assert "memory" not in {i.name for i in dec.get_inputs()}


def test_a_spectrum_is_projected_once_for_every_peptide_scored_against_it(tmp_path):
    """Two peptides scored against one spectrum reuse one projection and must agree with PyTorch."""
    net, _ = build(tmp_path)
    fx = export.fixture(TINY)
    gx = export.as_graph(fx)
    names = export.cross_names(TINY.dec_layers)
    enc = ort.InferenceSession(str(tmp_path / "m" / "encoder.onnx"))
    dec = ort.InferenceSession(str(tmp_path / "m" / "decoder.onnx"))
    one = {k: gx[k][:1] for k in ("mz", "intensity", "pad")}
    cross = dict(zip(names, enc.run(None, {k: v.numpy() for k, v in one.items()})[1:]))
    for width in (2, 5):
        tokens = fx["tokens"][:1, :width]
        got = dec.run(None, {"pad": one["pad"].numpy(), "mass": gx["mass"][:1].numpy(),
                             "charge": gx["charge"][:1].numpy(),
                             "tokens": tokens.to(torch.float32).numpy(), **cross})[0]
        with torch.no_grad():
            want = net(fx["mz"][:1], fx["intensity"][:1], fx["pad"][:1],
                       fx["mass"][:1], fx["charge"][:1], tokens).numpy()
        assert np.abs(got - want).max() < 1e-4, width
