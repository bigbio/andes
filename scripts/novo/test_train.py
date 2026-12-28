import itertools
import json

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import torch

import model
import shards
import train
import vocab


def write(path, rows=16, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    for i in range(rows):
        k = int(rng.integers(8, 14))
        n = int(rng.integers(3, 7))
        out.append(
            {
                "mz": (rng.random(k) * 1000 + 100).astype("float32").tolist(),
                "intensity": (rng.random(k) * 100 + 1).astype("float32").tolist(),
                "precursor_mz": float(rng.random() * 800 + 400),
                "charge": int(rng.integers(2, 4)),
                "tokens": rng.integers(3, 20, n).astype("int32").tolist(),
            }
        )
    pq.write_table(pa.Table.from_pylist(out), path)
    return out


def test_collate_pads_and_masks(tmp_path):
    rows = write(tmp_path / "a.parquet", rows=4)
    b = shards.collate(rows)
    assert b["mz"].shape[0] == 4 and b["pad"].dtype == torch.bool
    assert int((~b["pad"]).sum(1)[0]) == len(rows[0]["mz"])
    assert float(b["intensity"].max()) == pytest.approx(1.0)
    assert b["lengths"].tolist() == [len(r["tokens"]) for r in rows]
    charge = rows[0]["charge"]
    assert float(b["mass"][0]) == pytest.approx((rows[0]["precursor_mz"] - shards.PROTON) * charge, rel=1e-6)


def test_seeded_order_is_repeatable_and_complete(tmp_path):
    write(tmp_path / "a.parquet", seed=1)
    write(tmp_path / "b.parquet", seed=2)
    paths = shards.files([tmp_path])
    one = [r["precursor_mz"] for r in shards.rows(paths, seed=5, buffer=4)]
    two = [r["precursor_mz"] for r in shards.rows(paths, seed=5, buffer=4)]
    plain = [r["precursor_mz"] for r in shards.rows(paths)]
    assert one == two and sorted(one) == sorted(plain) and len(plain) == 32


def test_rows_interleave_across_shards(tmp_path):
    for f in range(16):
        rng = np.random.default_rng(f)
        pq.write_table(
            pa.Table.from_pylist(
                [
                    {
                        "mz": (rng.random(6) * 1000 + 100).astype("float32").tolist(),
                        "intensity": (rng.random(6) * 100 + 1).astype("float32").tolist(),
                        "precursor_mz": float(f * 1000 + i),
                        "charge": 2,
                        "tokens": [5, 6, 7],
                    }
                    for i in range(16)
                ]
            ),
            tmp_path / f"s{f:02d}.parquet",
        )
    paths = shards.files([tmp_path])
    got = list(itertools.islice(shards.rows(paths, seed=3, buffer=8), 32))
    assert len({int(r["precursor_mz"]) // 1000 for r in got}) >= 5


def test_schedule_warms_up_then_decays():
    assert train.schedule(0, 100, 10) < train.schedule(9, 100, 10) <= 1.0
    assert train.schedule(100, 100, 10) == pytest.approx(0.1)


def test_tiny_model_fits_a_handful_of_spectra(tmp_path):
    write(tmp_path / "t.parquet", rows=8)
    args = train.parser().parse_args(
        [
            "--train", str(tmp_path / "t.parquet"), "--valid", str(tmp_path / "t.parquet"),
            "--out", str(tmp_path / "out"), "--steps", "300", "--batch", "8", "--lr", "3e-3",
            "--warmup", "20", "--smoothing", "0.0", "--log", "50", "--device", "cpu",
            "--dim", "64", "--heads", "4", "--ff", "128", "--enc", "2", "--dec", "2",
        ]
    )
    result = train.train(args)
    first, last = result["history"][0]["loss"], result["history"][-1]["loss"]
    assert last < 0.5 * first
    assert result["validation"]["token_accuracy"] > 0.9
    assert (tmp_path / "out" / "model.pt").exists()
    saved = np.load(tmp_path / "out" / "valid.npz")
    assert saved["scores"].shape == saved["correct"].shape == (8,)
    assert json.loads((tmp_path / "out" / "metrics.json").read_text())["seed"] == 0


def fixed(path, rows=8, n=5, seed=0):
    """Rows whose token lists all have the same length, so the batch width is known."""
    rng = np.random.default_rng(seed)
    out = [
        {
            "mz": (rng.random(6) * 1000 + 100).astype("float32").tolist(),
            "intensity": (rng.random(6) * 100 + 1).astype("float32").tolist(),
            "precursor_mz": float(rng.random() * 800 + 400),
            "charge": 2,
            "tokens": rng.integers(3, 20, n).astype("int32").tolist(),
        }
        for _ in range(rows)
    ]
    pq.write_table(pa.Table.from_pylist(out), path)
    return out


@pytest.mark.parametrize("width", [2, 5, vocab.MAX_TOKENS + 1])
def test_evaluate_survives_a_short_or_full_greedy_result(tmp_path, monkeypatch, width):
    fixed(tmp_path / "t.parquet", rows=8, n=5)
    paths = shards.files([tmp_path])
    net = model.Novo(model.Config(dim=32, heads=4, ff=64, enc_layers=1, dec_layers=1, dropout=0.0))

    def fake(net, mz, intensity, pad, mass, charge, steps=None):
        return torch.full((mz.shape[0], width), vocab.EOS, dtype=torch.long)

    monkeypatch.setattr(model, "greedy", fake)
    metrics, scores, correct = train.evaluate(net, paths, 4, "cpu")
    assert metrics["spectra"] == 8
    assert scores.shape == correct.shape == (8,)
    assert metrics["peptide_recall"] == 0.0


def test_separation_ranks_correct_calls_above_wrong_ones():
    perfect = train.separation(np.array([0.1, 0.2, 0.3, 0.4]), np.array([0.0, 0.0, 1.0, 1.0]))
    assert perfect == pytest.approx(1.0)
    inverted = train.separation(np.array([0.4, 0.3, 0.2, 0.1]), np.array([0.0, 0.0, 1.0, 1.0]))
    assert inverted == pytest.approx(0.0)
    mixed = train.separation(np.array([0.1, 0.3, 0.2, 0.4]), np.array([0.0, 0.0, 1.0, 1.0]))
    assert mixed == pytest.approx(0.75)


def test_separation_averages_ties_and_reports_nothing_without_both_classes():
    tied = train.separation(np.array([0.5, 0.5, 0.5, 0.5]), np.array([0.0, 0.0, 1.0, 1.0]))
    assert tied == pytest.approx(0.5)
    assert train.separation(np.array([0.1, 0.2]), np.array([1.0, 1.0])) is None
    assert train.separation(np.array([0.1, 0.2]), np.array([0.0, 0.0])) is None
    assert train.separation(np.array([]), np.array([])) is None


def test_evaluate_reports_the_separation_it_measured(tmp_path, monkeypatch):
    fixed(tmp_path / "t.parquet", rows=8, n=5)
    paths = shards.files([tmp_path])
    net = model.Novo(model.Config(dim=32, heads=4, ff=64, enc_layers=1, dec_layers=1, dropout=0.0))

    def fake(net, mz, intensity, pad, mass, charge, steps=None):
        return torch.full((mz.shape[0], 6), vocab.EOS, dtype=torch.long)

    monkeypatch.setattr(model, "greedy", fake)
    metrics, scores, correct = train.evaluate(net, paths, 4, "cpu")
    assert "separation" in metrics
    assert metrics["separation"] is None


def test_defaults_follow_the_single_pass_recipe():
    args = train.parser().parse_args(["--train", "a", "--valid", "b", "--out", "c", "--steps", "600000"])
    assert args.smoothing == 0.01
    assert args.dropout == 0.0
    assert train.warmup(args.warmup, args.steps) == 100_000
    assert train.warmup(7, args.steps) == 7
    assert train.warmup(None, 3) >= 1


def test_training_resumes_from_its_checkpoint(tmp_path):
    fixed(tmp_path / "t.parquet", rows=8, n=5)

    def args(steps):
        return train.parser().parse_args(
            [
                "--train", str(tmp_path / "t.parquet"), "--valid", str(tmp_path / "t.parquet"),
                "--out", str(tmp_path / "out"), "--steps", str(steps), "--batch", "8",
                "--warmup", "5", "--log", "10", "--checkpoint", "10", "--device", "cpu",
                "--dim", "32", "--heads", "4", "--ff", "64", "--enc", "1", "--dec", "1",
            ]
        )

    first = train.train(args(20))
    assert first["steps"] == 20
    saved = torch.load(tmp_path / "out" / "model.pt", map_location="cpu", weights_only=True)
    assert saved["step"] == 20 and "optimizer" in saved
    again = train.train(args(40))
    assert again["steps"] == 40
    assert again["history"][0]["step"] > 20


def test_loss_ignores_padding():
    torch.manual_seed(0)
    net = model.Novo(model.Config(dim=32, heads=4, ff=64, enc_layers=1, dec_layers=1, dropout=0.0)).eval()
    rows = [
        {"mz": [200.0, 300.0], "intensity": [1.0, 2.0], "precursor_mz": 500.0, "charge": 2, "tokens": [5, 6, 7]},
        {"mz": [250.0], "intensity": [1.0], "precursor_mz": 600.0, "charge": 2, "tokens": [8]},
    ]
    both = train.loss(net, shards.collate(rows), 0.0)[0]
    a = train.loss(net, shards.collate(rows[:1]), 0.0)[0]
    b = train.loss(net, shards.collate(rows[1:]), 0.0)[0]
    assert float(both) == pytest.approx((float(a) * 4 + float(b) * 2) / 6, rel=1e-4)


def test_resume_refuses_a_different_shape(tmp_path):
    fixed(tmp_path / "t.parquet", rows=8, n=5)

    def args(dim):
        return train.parser().parse_args(
            [
                "--train", str(tmp_path / "t.parquet"), "--valid", str(tmp_path / "t.parquet"),
                "--out", str(tmp_path / "out"), "--steps", "10", "--batch", "8",
                "--warmup", "5", "--log", "10", "--checkpoint", "10", "--device", "cpu",
                "--dim", str(dim), "--heads", "4", "--ff", "64", "--enc", "1", "--dec", "1",
            ]
        )

    train.train(args(32))
    with pytest.raises(SystemExit):
        train.train(args(64))
