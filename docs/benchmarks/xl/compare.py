"""compare.py tagA tagB ...: per dataset, true CSMs at andes q<=1% (all classes), actual false share,
worst per-class false share (classes with >=50 accepted), and true CSMs at 1% actual FDP (within
each link class, summed). XLBENCH_DATASETS=heldout.json compares the held-out runs (manifest.py).
Every selected dataset (ONLY restricts) must be scored in every tag; otherwise this exits with
the missing ones, so that no total is over fewer datasets than selected."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import manifest


def incomplete(summaries, names):
    """For each of `names` that a tag of `summaries` (tag: summary.json) has no scored result for
    (no entry, or the error entry of a failed run), the tags that lack it."""
    out = {}
    for n in names:
        tags = [t for t, s in summaries.items() if 'all' not in s.get(n, {})]
        if tags:
            out[n] = tags
    return out


def main(tags):
    S = {t: json.load(open(os.path.join(os.environ.get('XLBENCH_DATA', '.'), 'results', t, 'summary.json'))) for t in tags}
    names = manifest.load()
    missing = incomplete(S, [n['name'] for n in names])
    if missing:
        sys.exit('no scored result, run these again before comparing: '
                 + '; '.join(f"{n} ({', '.join(t)})" for n, t in missing.items()))
    print(f"{'dataset':18}" + ''.join(f"| {t[:22]:>22} " for t in tags))
    print(f"{'':18}" + ''.join(f"| {'true@1%  fdp  wcls  @act':>22} " for t in tags))
    tot = {t: [0, 0] for t in tags}
    for n in names:
        row = f"{n['name']:18}"
        for t in tags:
            r = S[t][n['name']]; a = r['all']
            worst = max([r[c]['fdp'] for c in ('intra', 'homotypic', 'inter', 'inter_ambiguous') if c in r and r[c]['csm'] >= 50] or [0])
            true = a['csm'] - a['false']
            tot[t][0] += true; tot[t][1] += a['true_at_1pct_actual']
            row += f"| {true:6d} {a['fdp']*100:4.1f} {worst*100:5.1f} {a['true_at_1pct_actual']:6d} "
        print(row)
    print(f"{'TOTAL':18}" + ''.join(f"| {tot[t][0]:6d}            {tot[t][1]:6d} " for t in tags))


if __name__ == '__main__':
    main(sys.argv[1:])
