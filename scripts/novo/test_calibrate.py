import numpy as np

import calibrate


def test_fit_is_monotone_and_never_reorders():
    rng = np.random.default_rng(0)
    scores = rng.normal(size=500)
    correct = (rng.random(500) < 1 / (1 + np.exp(-3 * scores))).astype(float)
    table = calibrate.fit(scores, correct)
    probs = [p for _, p in table]
    assert probs == sorted(probs)
    probe = np.sort(rng.normal(size=50))
    mapped = [calibrate.apply(table, s) for s in probe]
    assert mapped == sorted(mapped)


def test_perfect_separation_gives_zero_and_one():
    scores = np.array([-5.0, -4.0, -3.0, -1.0, -0.5, -0.1])
    correct = np.array([0, 0, 0, 1, 1, 1], dtype=float)
    table = calibrate.fit(scores, correct)
    assert calibrate.apply(table, -4.5) == 0.0
    assert calibrate.apply(table, -0.2) == 1.0


def test_apply_is_flat_outside_the_knots():
    table = [(-2.0, 0.1), (-1.0, 0.9)]
    assert calibrate.apply(table, -10.0) == 0.1
    assert calibrate.apply(table, 10.0) == 0.9
    assert calibrate.apply(table, -1.5) == 0.9


def test_table_is_capped():
    scores = np.arange(1000, dtype=float)
    correct = (scores > 500).astype(float) * (np.arange(1000) % 3 != 0)
    assert len(calibrate.fit(scores, correct)) <= calibrate.KNOTS


def test_pooled_blocks_use_the_mean_of_the_pool():
    scores = np.array([1.0, 2.0, 3.0])
    correct = np.array([1.0, 0.0, 1.0])
    table = calibrate.fit(scores, correct)
    assert calibrate.apply(table, 1.0) == calibrate.apply(table, 2.0) == 0.5
