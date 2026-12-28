import pandas as pd
import pytest

import split


def runs(rows):
    return pd.DataFrame(rows, columns=["dataset", "run", "instrument", "dissociation"])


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
    "instrument,dissociation,family",
    [
        ("Orbitrap Astral", "HCD", "astral"),
        ("timsTOF Pro 2", "CID", "timstof"),
        ("TripleTOF 5600", "CID", "sciex tof"),
        ("ZenoTOF 7600", "CID", "sciex tof"),
        ("Bruker maXis", "CID", "bruker maxis"),
        ("LTQ Orbitrap Velos", "CID", "ion-trap-ms2"),
        ("LTQ Orbitrap Velos", "HCD", "orbitrap"),
        ("Q Exactive HF-X", "HCD", "orbitrap"),
        ("Q Exactive", "beam-type collision-induced dissociation", "orbitrap"),
        ("LTQ Orbitrap Velos", "CID; HCD", "orbitrap"),
        ("LTQ Orbitrap Velos", "collision-induced dissociation", "ion-trap-ms2"),
    ],
)
def test_family_from_instrument_and_acquisition_fields(instrument, dissociation, family):
    assert split.family(instrument, dissociation) == family


def test_no_run_in_two_roles_and_no_dataset_split():
    table = runs(
        [(f"PXD{i:06d}", f"r{j}", "Q Exactive", "HCD") for i in range(100, 160) for j in range(3)]
    )
    out = split.build_split(table, exclude=set(), holdout_families={"astral"})
    assert not out.duplicated(["dataset", "run"]).any()
    assert (out.groupby("dataset")["role"].nunique() == 1).all()
    assert {"train", "valid", "holdout_dataset"} <= set(out["role"])


def test_holdout_family_takes_the_whole_dataset():
    table = runs(
        [
            ("PXD000100", "a", "Orbitrap Astral", "HCD"),
            ("PXD000100", "b", "Q Exactive", "HCD"),
            ("PXD000101", "a", "Q Exactive", "HCD"),
        ]
    )
    out = split.build_split(table, exclude=set(), holdout_families={"astral"})
    assert set(out[out.dataset == "PXD000100"]["role"]) == {"holdout_family"}
    assert set(out[out.dataset == "PXD000101"]["role"]) != {"holdout_family"}


def test_excluded_accessions_absent():
    table = runs(
        [
            ("PXD070049", "a", "Orbitrap Astral", "HCD"),
            ("PXD008055", "a", "Q Exactive", "HCD"),
            ("PXD000100", "a", "Q Exactive", "HCD"),
        ]
    )
    exclude = split.reserved_accessions() | {"PXD070049"}
    assert {"PXD008055", "PXD021992", "PXD044701", "PXD023131"} <= exclude
    out = split.build_split(table, exclude=exclude, holdout_families=set())
    assert list(out["dataset"].unique()) == ["PXD000100"]


def test_roles_do_not_depend_on_row_order_or_a_seed():
    table = runs(
        [(f"PXD{i:06d}", "r", "Q Exactive", "HCD") for i in range(100, 200)]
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


def test_an_unrecognised_instrument_is_counted_and_named(capsys):
    table = runs(
        [
            ("PXD000100", "a", "X500R QTOF", "CID"),
            ("PXD000100", "b", "X500R QTOF", "CID"),
            ("PXD000101", "a", "Q Exactive", "HCD"),
            ("PXD000102", "a", "Orbitrap Exploris 480", "HCD"),
            ("PXD000103", "a", "Orbitrap Eclipse", "HCD"),
        ]
    )
    split.build_split(table, exclude=set(), holdout_families=set())
    message = capsys.readouterr().err
    assert "2 runs" in message and "x500r qtof" in message
    assert "exactive" not in message and "exploris" not in message and "eclipse" not in message
