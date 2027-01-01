import torch

import model
import vocab

TINY = model.Config(dim=32, heads=4, ff=64, enc_layers=2, dec_layers=2, dropout=0.0)


def batch(b=3, peaks=12, n=6, seed=0):
    g = torch.Generator().manual_seed(seed)
    mz = torch.rand(b, peaks, generator=g) * 1500 + 100
    inten = torch.rand(b, peaks, generator=g)
    pad = torch.zeros(b, peaks, dtype=torch.bool)
    mass = torch.rand(b, generator=g) * 3000 + 500
    charge = torch.randint(1, 5, (b,), generator=g)
    tokens = torch.randint(3, 25, (b, n), generator=g)
    return mz, inten, pad, mass, charge, tokens


def tiny():
    torch.manual_seed(1)
    return model.Novo(TINY).eval()


def test_parameter_count_near_30m():
    count = model.parameters(model.Novo())
    assert 25_000_000 <= count <= 35_000_000, count


def test_teacher_forced_logprob_matches_stepwise():
    net = tiny()
    mz, inten, pad, mass, charge, tokens = batch()
    lengths = torch.full((3,), 6)
    with torch.no_grad():
        memory = net.encode(mz, inten, pad)
        full = model.token_logprobs(net.decode(memory, pad, mass, charge, tokens), tokens, lengths)
        steps = []
        for i in range(7):
            logp = net.decode(memory, pad, mass, charge, tokens[:, :i])[:, -1]
            tgt = tokens[:, i] if i < 6 else torch.full((3,), vocab.EOS)
            steps.append(logp.gather(-1, tgt[:, None]).squeeze(-1))
    assert torch.allclose(full, torch.stack(steps, 1), atol=1e-4)


def test_future_tokens_do_not_change_earlier_logprobs():
    net = tiny()
    mz, inten, pad, mass, charge, tokens = batch()
    other = tokens.clone()
    other[:, 4:] = 7
    with torch.no_grad():
        memory = net.encode(mz, inten, pad)
        a = net.decode(memory, pad, mass, charge, tokens)
        b = net.decode(memory, pad, mass, charge, other)
    assert torch.allclose(a[:, :5], b[:, :5], atol=1e-5)
    assert not torch.allclose(a[:, 5:], b[:, 5:], atol=1e-3)


def test_padded_peaks_do_not_change_the_output():
    net = tiny()
    mz, inten, pad, mass, charge, tokens = batch(b=2, peaks=10)
    short = net(mz, inten, pad, mass, charge, tokens)
    mz2 = torch.cat([mz, torch.full((2, 5), 999.0)], 1)
    inten2 = torch.cat([inten, torch.full((2, 5), 5.0)], 1)
    pad2 = torch.cat([pad, torch.ones(2, 5, dtype=torch.bool)], 1)
    longer = net(mz2, inten2, pad2, mass, charge, tokens)
    assert torch.allclose(short, longer, atol=1e-4)


def test_targets_put_the_end_token_after_each_sequence():
    tokens = torch.tensor([[5, 6, 7], [8, 9, vocab.PAD]])
    got = model.targets(tokens, torch.tensor([3, 2]))
    assert got.tolist() == [[5, 6, 7, vocab.EOS], [8, 9, vocab.EOS, vocab.PAD]]


def test_logprobs_are_zero_past_the_end():
    net = tiny()
    mz, inten, pad, mass, charge, tokens = batch(b=2)
    tokens[1, 3:] = vocab.PAD
    lengths = torch.tensor([6, 3])
    got = model.token_logprobs(net(mz, inten, pad, mass, charge, tokens), tokens, lengths)
    assert (got[1, 4:] == 0).all() and (got[1, :4] < 0).all()


def test_greedy_stops_and_returns_ids():
    net = tiny()
    mz, inten, pad, mass, charge, _ = batch()
    out = model.greedy(net, mz, inten, pad, mass, charge, steps=5)
    assert out.shape == (3, 5) and out.dtype == torch.long


def test_greedy_keeps_within_the_position_table():
    net = tiny()
    mz, inten, pad, mass, charge, _ = batch()
    out = model.greedy(net, mz, inten, pad, mass, charge, steps=TINY.max_tokens + 50)
    assert out.shape[1] <= TINY.max_tokens + 1


def test_decode_accepts_a_full_length_peptide():
    net = tiny()
    mz, inten, pad, mass, charge, _ = batch(n=TINY.max_tokens)
    tokens = torch.randint(3, 25, (3, TINY.max_tokens))
    with torch.no_grad():
        got = net(mz, inten, pad, mass, charge, tokens)
    assert got.shape == (3, TINY.max_tokens + 1, TINY.size)


def decode_projecting_in_every_block(net, memory, pad, mass, charge, tokens):
    """The decoder as it read the memory before the projection was hoisted into the encoder.

    Each block projects the memory to its own keys and values, which is what `Attention.forward`
    still does. Written out here so that the hoisted route can be held to it.
    """
    b, n = tokens.shape
    prec = (net.mass(mass) + net.charge(charge)).unsqueeze(1)
    start = (mass * 0).to(tokens.dtype)[:, None] + vocab.BOS
    x = torch.cat([prec, net.tok(torch.cat([start, tokens], 1))], 1)
    x = x + net.pos.weight[: n + 2]
    self_bias = net.causal[:, :, : n + 2, : n + 2]
    memory_bias = model.key_bias(pad)
    for block in net.dec:
        y = block.n1(x)
        x = x + block.self_att(y, y, self_bias)
        x = x + block.cross_att(block.n2(x), memory, memory_bias)
        x = x + block.ff(block.n3(x))
    return net.head(net.dec_norm(x[:, 1:])).log_softmax(-1)


def test_projecting_the_memory_once_gives_what_projecting_it_per_block_gave():
    """The hoist moves when the keys and values are computed, and must move no arithmetic."""
    net = tiny()
    net.eval()
    mz, inten, pad, mass, charge, tokens = batch()
    with torch.no_grad():
        memory = net.encode(mz, inten, pad)
        hoisted = net.decode(memory, pad, mass, charge, tokens)
        per_block = decode_projecting_in_every_block(net, memory, pad, mass, charge, tokens)
    assert torch.equal(hoisted, per_block)
