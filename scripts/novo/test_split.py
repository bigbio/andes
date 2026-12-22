import pandas as pd
import pytest

import split


def runs(rows):
    return pd.DataFrame(rows, columns=["dataset", "run", "instrument", "dissociation", "analyser"])


def test_instrument_spellings_collapse():
    names = [
        "Orbitrap Fusion Lumos",
        "orbitrap fusion lumos",
        "Thermo Fisher Scientific Orbitrap Fusion Lumos",
    ]
    assert len({split.normalise_instrument(n) for n in names}) == 1
    assert split.normalise_instrument("Q Exactive") == split.normalise_instrument("q exactive")
    assert split.normalise_instrument("Q Exactive HF") != split.normalise_instrument("Q Exactive")


@pytest.mark.parametrize(
    "instrument,dissociation,analyser,family",
    [
        ("Orbitrap Astral", "HCD", "orbitrap", "astral"),
        ("timsTOF Pro 2", "CID", "tof", "timstof"),
        ("TripleTOF 5600", "CID", "tof", "sciex tof"),
        ("ZenoTOF 7600", "CID", "tof", "sciex tof"),
        ("Bruker maXis", "CID", "tof", "bruker maxis"),
        ("LTQ Orbitrap Velos", "CID", "ion trap", "ion-trap-ms2"),
        ("LTQ Orbitrap Velos", "HCD", "orbitrap", "orbitrap"),
        ("Q Exactive HF-X", "HCD", "orbitrap", "orbitrap"),
    ],
)
def test_family_from_instrument_and_acquisition_fields(instrument, dissociation, analyser, family):
    assert split.family(instrument, dissociation, analyser) == family


def test_no_run_in_two_roles_and_no_dataset_split():
    table = runs(
        [(f"PXD{i:06d}", f"r{j}", "Q Exactive", "HCD", "orbitrap") for i in range(100, 160) for j in range(3)]
    )
    out = split.build_split(table, exclude=set(), holdout_families={"astral"})
    assert not out.duplicated(["dataset", "run"]).any()
    assert (out.groupby("dataset")["role"].nunique() == 1).all()
    assert {"train", "valid", "holdout_dataset"} <= set(out["role"])


def test_holdout_family_takes_the_whole_dataset():
    table = runs(
        [
            ("PXD000100", "a", "Orbitrap Astral", "HCD", "orbitrap"),
            ("PXD000100", "b", "Q Exactive", "HCD", "orbitrap"),
            ("PXD000101", "a", "Q Exactive", "HCD", "orbitrap"),
        ]
    )
    out = split.build_split(table, exclude=set(), holdout_families={"astral"})
    assert set(out[out.dataset == "PXD000100"]["role"]) == {"holdout_family"}
    assert set(out[out.dataset == "PXD000101"]["role"]) != {"holdout_family"}


def test_excluded_accessions_absent():
    table = runs(
        [
            ("PXD070049", "a", "Orbitrap Astral", "HCD", "orbitrap"),
            ("PXD008055", "a", "Q Exactive", "HCD", "orbitrap"),
            ("PXD000100", "a", "Q Exactive", "HCD", "orbitrap"),
        ]
    )
    exclude = split.reserved_accessions() | {"PXD070049"}
    assert {"PXD008055", "PXD021992", "PXD044701", "PXD023131"} <= exclude
    out = split.build_split(table, exclude=exclude, holdout_families=set())
    assert list(out["dataset"].unique()) == ["PXD000100"]


def test_roles_do_not_depend_on_row_order_or_a_seed():
    table = runs(
        [(f"PXD{i:06d}", "r", "Q Exactive", "HCD", "orbitrap") for i in range(100, 200)]
    )
    first = split.build_split(table, exclude=set(), holdout_families=set())
    second = split.build_split(table.sample(frac=1, random_state=3), exclude=set(), holdout_families=set())
    merged = first.merge(second, on=["dataset", "run"])
    assert (merged["role_x"] == merged["role_y"]).all()


def test_benchmark_accessions_are_read_from_docs(tmp_path):
    (tmp_path / "a.md").write_text("see PXD070049 and PXD001819 here")
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "b.md").write_text("PXD004107")
    assert split.benchmark_accessions(tmp_path) == {"PXD070049", "PXD001819", "PXD004107"}
