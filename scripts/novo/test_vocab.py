import csv

import pytest

import vocab

FIXTURE = vocab.ROOT / "crates" / "onnx-infer" / "fixtures" / "novo_tokens.tsv"


def cases():
    with open(FIXTURE) as f:
        return [(r["proforma"], r["tokens"]) for r in csv.DictReader(f, delimiter="\t")]


@pytest.mark.parametrize("proforma,expected", cases())
def test_shared_fixture(proforma, expected):
    got = vocab.tokens(proforma)
    assert (" ".join(got) if got is not None else "-") == expected


def test_special_ids_are_fixed():
    t = vocab.table()
    assert (t["<pad>"], t["<bos>"], t["<eos>"]) == (vocab.PAD, vocab.BOS, vocab.EOS) == (0, 1, 2)


def test_isoleucine_and_leucine_share_a_token():
    assert vocab.tokenise("AILK") == vocab.tokenise("ALLK")


def test_vocabulary_has_no_duplicate_tokens():
    lines = vocab.VOCAB.read_text().splitlines()[1:]
    assert len({line.split("\t")[0] for line in lines}) == len(lines) == vocab.size()


def test_delta_token_for_an_unlisted_modification_follows_its_residue():
    assert vocab.tokens("AAAK[UNIMOD:5]") == ["A", "A", "A", "K", "<d+43>"]
    assert vocab.tokens("[UNIMOD:5]-AAAK") == ["<d+43>", "A", "A", "A", "K"]


def test_delta_token_is_not_used_when_the_modification_has_its_own_token():
    assert vocab.tokens("AAAK[UNIMOD:121]") == ["A", "A", "A", "K[UNIMOD:121]"]


@pytest.mark.parametrize("unimod,shift", [(1, 42), (4, 57), (7, 1), (21, 80), (35, 16), (737, 229)])
def test_shift_is_the_nearest_dalton_of_the_unimod_mass(unimod, shift):
    assert vocab.deltas()[unimod] == shift


def test_shift_outside_the_token_range_falls_back_to_one_token():
    assert vocab.tokens("AAAK[UNIMOD:50]") == ["A", "A", "A", "K", "<dother>"]
    assert vocab.tokens("AAAK[UNIMOD:1287]") == ["A", "A", "A", "K", "<dother>"]
    assert vocab.tokens("AAAK[UNIMOD:213]") == ["A", "A", "A", "K", "<dother>"]


def test_a_modification_unimod_does_not_know_is_not_scored():
    assert vocab.tokenise("AAAK[UNIMOD:999]") is None
    assert vocab.tokenise("AAAK[UNIMOD:999999]") is None


@pytest.mark.parametrize("token", ["R[UNIMOD:7]", "P[UNIMOD:35]", "K[UNIMOD:35]"])
def test_sparse_biological_modifications_keep_their_residue(token):
    assert vocab.tokens(f"AA{token}") == ["A", "A", token]


def test_delta_tokens_count_towards_the_token_limit():
    assert len(vocab.tokenise("A" * 20 + "G[UNIMOD:5]" * 10)) == 40
    assert vocab.tokenise("A" * 21 + "G[UNIMOD:5]" * 10) is None
