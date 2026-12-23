import json

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import extract
import vocab


def psm(rows):
    return pd.DataFrame(rows, columns=["scan", "peptidoform", "charge", "is_decoy"])


def test_flatten_scan_accepts_one_element_lists():
    assert extract.flatten_scan([1234]) == 1234
    assert extract.flatten_scan(77) == 77
    with pytest.raises(ValueError):
        extract.flatten_scan([1, 2])
    with pytest.raises(ValueError):
        extract.flatten_scan(None)


def test_one_row_per_scan_and_decoys_give_none():
    table = psm(
        [
            ([5], "PEPTIDEK", 2, False),
            ([5], "PEPTIDEK", 2, False),
            ([6], "AAAAK", 2, True),
        ]
    )
    got, stats = extract.labels(table)
    assert list(got) == [5]
    assert got[5]["tokens"] == vocab.tokenise("PEPTIDEK")
    assert stats["decoy"] == 1 and stats["duplicate"] == 1


def test_scans_with_conflicting_peptides_are_dropped():
    table = psm([([5], "PEPTIDEK", 2, False), ([5], "PEPTIDER", 2, False), ([7], "AAAAK", 3, False)])
    got, stats = extract.labels(table)
    assert list(got) == [7] and stats["conflict"] == 1


def test_untokenisable_peptides_are_counted_and_dropped():
    table = psm([([5], "A" * 41, 2, False), ([6], "PEPX[UNIMOD:99999]K", 2, False), ([7], "AAAAK", 2, False)])
    got, stats = extract.labels(table)
    assert list(got) == [7] and stats["untokenisable"] == 2


def test_top_peaks_keeps_the_most_intense_in_mass_order():
    mz = np.arange(500, dtype=np.float64) + 100
    inten = np.arange(500, dtype=np.float32)
    got_mz, got_i = extract.top_peaks(mz, inten, 200)
    assert len(got_mz) == 200 and list(got_mz) == sorted(got_mz)
    assert set(got_i) == set(np.arange(300, 500, dtype=np.float32))
    short_mz, _ = extract.top_peaks(mz[:50], inten[:50], 200)
    assert len(short_mz) == 50


def spectra(scans, ok=True):
    return pd.DataFrame(
        {
            "scan": scans,
            "precursor_mz": [500.0 + s for s in scans],
            "precursor_charge": [2] * len(scans),
            "precursor_ok": [ok] * len(scans),
            "mz_array": [np.linspace(100, 1000, 300) for _ in scans],
            "intensity_array": [np.arange(300, dtype=np.float32) + 1 for _ in scans],
        }
    )


def test_examples_join_on_scan_and_use_the_psm_charge():
    got, stats = extract.labels(psm([([5], "PEPTIDEK", 3, False), ([9], "AAAAK", 2, False)]))
    rows, drop = extract.examples("PXD1", "run1", "train", spectra([5, 6]), got)
    assert [r["scan"] for r in rows] == [5]
    assert rows[0]["charge"] == 3 and len(rows[0]["mz"]) == 200 and rows[0]["role"] == "train"
    assert drop["no_spectrum"] == 1


def test_scans_with_unreliable_precursor_are_skipped():
    got, _ = extract.labels(psm([([5], "PEPTIDEK", 2, False)]))
    rows, drop = extract.examples("PXD1", "run1", "train", spectra([5], ok=False), got)
    assert rows == [] and drop["precursor"] == 1


def test_cap_is_deterministic_and_seedless():
    keys = list(range(1000))
    a = extract.capped("PXD1", "r", keys, 100)
    b = extract.capped("PXD1", "r", list(reversed(keys)), 100)
    assert a == b and len(a) == 100
    assert extract.capped("PXD1", "r", keys, None) == sorted(keys)


def corpus(tmp_path):
    root = tmp_path / "corpus"
    for ds, runs in {"PXD1": ["a"], "PXD2": ["b"]}.items():
        (root / "spectra" / ds).mkdir(parents=True)
        spectra([5]).to_parquet(root / "spectra" / ds / f"{runs[0]}.parquet")
        (root / "projects" / ds).mkdir(parents=True)
        pd.DataFrame(
            {"run_file_name": [runs[0]], "scan": [[5]], "peptidoform": ["PEPTIDEK"], "charge": [2], "is_decoy": [False]}
        ).to_parquet(root / "projects" / ds / f"{ds}.psm.parquet")
    return root


def plan_table():
    return pd.DataFrame(
        {
            "dataset": ["PXD1", "PXD2"],
            "run": ["a", "b"],
            "run_file_name": ["a", "b"],
            "family": ["orbitrap", "orbitrap"],
            "role": ["train", "holdout_family"],
        }
    )


def test_only_roles_requested_are_read(tmp_path):
    root = corpus(tmp_path)
    opened = []
    real = pq.read_table

    def spy(path, *a, **k):
        opened.append(str(path))
        return real(path, *a, **k)

    pq.read_table, saved = spy, pq.read_table
    try:
        extract.run(root, plan_table(), ["train"], tmp_path / "out", cap=None)
    finally:
        pq.read_table = saved
    assert opened and not any("PXD2" in p for p in opened)
    assert (tmp_path / "out" / "train" / "PXD1" / "a.parquet").exists()
    assert not (tmp_path / "out" / "holdout_family").exists()


def test_run_writes_shards_the_trainer_reads_and_stats(tmp_path):
    root = corpus(tmp_path)
    extract.run(root, plan_table(), ["train", "holdout_family"], tmp_path / "out", cap=None)
    import shards

    rows = list(shards.rows(shards.files([tmp_path / "out" / "train"])))
    assert len(rows) == 1 and rows[0]["tokens"] == vocab.tokenise("PEPTIDEK")
    stats = json.loads((tmp_path / "out" / "stats" / "PXD1.json").read_text())
    assert stats["runs"]["a"]["written"] == 1 and stats["runs"]["a"]["role"] == "train"


def test_missing_spectra_file_is_reported_not_fatal(tmp_path):
    root = corpus(tmp_path)
    (root / "spectra" / "PXD1" / "a.parquet").unlink()
    extract.run(root, plan_table(), ["train"], tmp_path / "out", cap=None)
    stats = json.loads((tmp_path / "out" / "stats" / "PXD1.json").read_text())
    assert stats["runs"]["a"]["written"] == 0 and stats["runs"]["a"]["missing"] == "spectra"


def test_missing_psm_column_names_it(tmp_path):
    root = corpus(tmp_path)
    path = root / "projects" / "PXD1" / "PXD1.psm.parquet"
    pd.read_parquet(path).drop(columns=["peptidoform"]).to_parquet(path)
    with pytest.raises(ValueError, match="peptidoform"):
        extract.run(root, plan_table(), ["train"], tmp_path / "out", cap=None)


def test_every_dataset_goes_to_exactly_one_task():
    names = [f"PXD{i:06d}" for i in range(120)]
    owners = [extract.dealt(n, 16) for n in names]
    assert set(owners) <= set(range(16)) and len(set(owners)) > 10
    assert owners == [extract.dealt(n, 16) for n in names]
