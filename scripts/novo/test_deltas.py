import deltas
import vocab


def test_committed_table_matches_the_unimod_file():
    assert deltas.DELTAS.read_text() == deltas.deltas_text()


def test_committed_vocabulary_holds_the_delta_tokens_of_the_range_and_the_fallback():
    lines = deltas.VOCAB.read_text().splitlines()
    got = [line.split("\t")[0] for line in lines if "\tdelta\t" in line]
    assert got == [deltas.token(s) for s in range(deltas.LOW, deltas.HIGH + 1)] + [deltas.OTHER]


def test_every_unimod_modification_reaches_a_delta_token():
    table = deltas.read_obo()
    assert len(table) > 1000
    outside = [i for i, m in table.items() if not deltas.LOW <= deltas.bin_of(m) <= deltas.HIGH]
    assert outside, "the fallback token would be dead weight if every shift were in range"
    assert all(vocab.delta_token(i) is not None for i in table)
    assert {vocab.delta_token(i) for i in outside} == {vocab.table()[deltas.OTHER]}


def test_halves_round_up_on_both_sides_of_zero():
    assert deltas.bin_of(0.5) == 1
    assert deltas.bin_of(-0.5) == 0
    assert deltas.bin_of(42.010565) == 42
    assert deltas.bin_of(-0.984016) == -1
