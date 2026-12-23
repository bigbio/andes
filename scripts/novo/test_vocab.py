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
