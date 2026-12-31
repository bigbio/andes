import torch

import fixture
import model
import refcheck

TINY = model.Config(dim=32, heads=4, ff=64, enc_layers=2, dec_layers=2, dropout=0.0)
CASES = [("PEPTLDEK", 2), ("AC[UNIMOD:4]DEFGHK", 3)]


def build(peaks=16, seed=5):
    torch.manual_seed(3)
    net = model.Novo(TINY)
    net.eval()
    return fixture.reference(net, CASES, peaks, seed)


def test_the_reference_describes_every_case_at_the_asked_peak_count():
    ref = build(peaks=16)
    assert len(ref["cases"]) == len(CASES)
    assert len(ref["against"]["mz"]) == 16
    for case, (proforma, charge) in zip(ref["cases"], CASES):
        assert case["proforma"] == proforma
        assert case["charge"] == charge
        assert len(case["mz"]) == 16
        assert len(case["intensity"]) == 16


def test_the_gain_is_the_difference_of_the_two_recorded_passes():
    """The Rust scorer reads `own` only; the reference keeps both passes for inspection."""
    for case in build()["cases"]:
        for part in ("total", "mean", "min"):
            assert case["gain"][part] == case["own"][part] - case["against"][part]


def test_the_same_seed_gives_the_same_reference():
    assert build(seed=7) == build(seed=7)


def test_another_seed_gives_other_spectra():
    assert build(seed=7)["against"]["mz"] != build(seed=8)["against"]["mz"]


def test_refcheck_scores_at_the_peak_count_inference_uses():
    assert refcheck.PEAKS == model.TOP_PEAKS
