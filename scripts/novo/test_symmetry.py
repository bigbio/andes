import control
import symmetry


def test_clean_strips_flanks_modifications_and_merges_isoleucine():
    assert symmetry.clean("K.PEPTIDEK.G") == "PEPTLDEK"
    assert symmetry.clean("K.PEPT[UNIMOD:21]IDEK.G") == "PEPTLDEK"
    assert symmetry.clean("PEPTIDEK") == "PEPTLDEK"


def test_flip_reverses_all_but_the_last_residue():
    assert control.flip("PEPTIDEK") == "EDITPEPK"
    assert control.flip("AK") == "AK"
    assert control.flip("K") == "K"


def test_digest_cuts_after_k_and_r_but_not_before_proline():
    assert "AAAAAAK" in symmetry.digest("AAAAAAKDDDDDDR")
    assert all(p.count("K") + p.count("R") <= 3 for p in symmetry.digest("AAAAAAKDDDDDDRGGGGGGK"))
    assert symmetry.digest("AAAAAAKPDDDDDDR", missed=0) == ["AAAAAAKPDDDDDDR"]


def test_auc_is_a_half_for_identical_distributions_and_one_when_separated():
    assert symmetry.auc([1.0, 2.0, 3.0], [1.0, 2.0, 3.0]) == 0.5
    assert symmetry.auc([4.0, 5.0], [1.0, 2.0]) == 1.0
    assert symmetry.auc([1.0, 2.0], [4.0, 5.0]) == 0.0


def test_ngram_prefers_the_sequences_it_was_trained_on():
    net = symmetry.Ngram()
    for _ in range(50):
        net.add("ALGKDSTVER")
    assert net.logprob("ALGKDSTVER") > net.logprob("REVTSDKGLA")
