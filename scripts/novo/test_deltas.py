import deltas


def test_committed_table_matches_the_unimod_file():
    assert deltas.DELTAS.read_text() == deltas.deltas_text()


def test_committed_vocabulary_holds_exactly_the_delta_tokens_of_the_range():
    lines = deltas.VOCAB.read_text().splitlines()
    got = [line.split("\t")[0] for line in lines if "\tdelta\t" in line]
    assert got == [deltas.token(s) for s in range(deltas.LOW, deltas.HIGH + 1)]


def test_halves_round_up_on_both_sides_of_zero():
    assert deltas.bin_of(0.5) == 1
    assert deltas.bin_of(-0.5) == 0
    assert deltas.bin_of(42.010565) == 42
    assert deltas.bin_of(-0.984016) == -1
