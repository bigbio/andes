"""added.py TAG0 TAG1: the TT CSMs at andes q <= 1 % that TAG1 accepts and TAG0 does not
('added') and those TAG0 accepts and TAG1 does not ('dropped'), matched by spectrum within each
run, with their false counts from eval.py's truth. Also each tag's own accepted CSMs per pair
kind. Reads $XLBENCH_DATA/results/TAG/<run>/<run>.joined.xl.tsv (rescore_seeds.py), or
<run>.xl.tsv when there is no joined table; the datasets are manifest.load()'s (XLBENCH_DATASETS,
ONLY). Prints JSON: [accepted, false] summed over the datasets, for 'added' and 'dropped' over
all, per link class and per pair kind, and for each tag per pair kind. Pair kinds: full (both
peptides found by their doublets), half (one peptide by its doublet), open (a match found
without doublets, or a linker without doublets)."""
import collections, json, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eval as ev
import manifest


def pair_kind(value):
    """'full' or 'half' as the table gives them; anything else, an empty cell included, 'open'."""
    return value if value in ('full', 'half') else 'open'


def accepted(df, truth, q=0.01):
    """spectrum -> (true, pair kind, link class) for the TT rows of `df` at q-value <= q."""
    qv = pd.to_numeric(df['q_value'], errors='coerce')
    tt = df[(df['class'] == 'TT') & (qv <= q)]
    return {r.spectrum: (bool(truth.is_true(r)), pair_kind(r.pair_kind), r.link)
            for r in tt.itertuples(index=False)}


def split(acc0, acc1, out=None):
    """Adds to `out` ((group, key) -> [accepted, false]) the CSMs of acc1 missing from acc0
    ('added') and of acc0 missing from acc1 ('dropped'), under 'all', their link class and their
    pair kind, and each side's CSMs per pair kind under 'tag0' and 'tag1'."""
    out = collections.defaultdict(lambda: [0, 0]) if out is None else out
    for group, src, keys in (('added', acc1, acc1.keys() - acc0.keys()),
                             ('dropped', acc0, acc0.keys() - acc1.keys())):
        for s in keys:
            true, kind, link = src[s]
            for key in ('all', link, kind):
                out[(group, key)][0] += 1
                out[(group, key)][1] += not true
    for group, acc in (('tag0', acc0), ('tag1', acc1)):
        for true, kind, _ in acc.values():
            out[(group, kind)][0] += 1
            out[(group, kind)][1] += not true
    return out


def table(tag, name):
    base = os.path.join(os.environ.get('XLBENCH_DATA', '.'), 'results', tag, name, name)
    p = base + '.joined.xl.tsv'
    return pd.read_csv(p if os.path.exists(p) else base + '.xl.tsv', sep='\t',
                       low_memory=False, keep_default_na=False)


def main(tag0, tag1):
    out = collections.defaultdict(lambda: [0, 0])
    for d in manifest.load():
        truth = ev.truth_for(d['truth'])
        split(accepted(table(tag0, d['name']), truth), accepted(table(tag1, d['name']), truth), out)
    res = {}
    for (group, key), v in sorted(out.items()):
        res.setdefault({'tag0': tag0, 'tag1': tag1}.get(group, group), {})[key] = v
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
