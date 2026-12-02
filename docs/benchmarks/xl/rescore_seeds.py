"""rescore_seeds.py SOURCE ANDES TAG SEED [SEED ...]: rescore one search's cross-link table with
several seeds, without searching again.

For every dataset (manifest.py: datasets.json, or XLBENCH_DATASETS=heldout.json; ONLY
restricts) that has $XLBENCH_DATA/results/SOURCE/<run>/<run>.xl.tsv from a run.py search
without --rescore, and for every SEED, this runs

    ANDES cohort xl-fdr --database <the dataset's FASTA> --rescore-seed SEED -o <out> <table>

on that single table, joins the cohort's score, score_source, link and q_value back onto the
table by spectrum (join()), scores the joined table with eval.evaluate and writes
$XLBENCH_DATA/results/<TAG><SEED>/summary.json (one entry per dataset, as run.py writes it, with
the cohort command's wall time, CPU time and peak memory). A dataset already scored in a summary
is skipped; one whose cohort command failed (an `error` entry) is run again.

Why one table through the cohort is the per-search --rescore. `andes --xl --rescore` and
`andes cohort xl-fdr` run the same code (xl/rescoring.rs): the cohort pools the PIN rows of
its tables, here the one search's `<run>.xl.pin`, and trains the same class models on them
(intra-protein links with every feature, inter-links without the runner-up features,
homotypic links on the pair score), starting from the `search_score` column, which is the
pair score whether or not the search rescored. With andes at 7c46da6 or later each model is
the mean of 10 engine runs (seeds SEED to SEED + 9); at 31a3eba it is one model with seed
SEED. A search starts the seeds at 42 (or the --seed of --percolator-args).
The cohort makes the near-copy (inter_ambiguous) split against --database, a search against
the target proteins it searched. Three things can differ: the cohort runs the engine at its
default 3 threads and a search at --threads (the engine can differ slightly between thread
counts); the cohort writes scores with 4 decimals, which can tie rows a search keeps apart;
and the two near-copy splits flag a few rows differently. On the 15 benchmark runs the
cohort with one model and seed 42 found the same true CSMs at q <= 1 % as the search with
--rescore and --threads 4 on 13 runs, and 1 and 2 fewer on the other two
(docs/benchmarks/results/xl_rescore.json, arms B and single_s42), so the seed draws can be
run on the searches' tables in seconds instead of searching every run again per seed.
"""
import json, os, sys, time

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import eval as ev
import manifest
from run import run_measured

COHORT_COLUMNS = ['spectrum', 'link', 'score', 'score_source', 'q_value']


def join(table, cohort):
    """The search table `table` with its link, score, score_source and q_value replaced by those
    of the cohort's output `cohort` (both pandas DataFrames of an .xl.tsv), matched by spectrum.
    Rows without a score (spectra without a CSM) are not in the cohort's output and drop out.
    Raises AssertionError when the cohort's rows are not exactly the table's scored spectra."""
    scored = table[table['score'].notna()]
    assert scored['spectrum'].is_unique, 'the search table has two scored rows for one spectrum'
    assert cohort['spectrum'].is_unique, 'the cohort output has two rows for one spectrum'
    assert len(cohort) == len(scored), (len(cohort), len(scored))
    assert set(cohort['spectrum']) == set(scored['spectrum']), 'the cohort scored other spectra'
    return table.drop(columns=COHORT_COLUMNS[1:]).merge(cohort[COHORT_COLUMNS], on='spectrum', how='inner')


def done(summary, name):
    """Whether `summary` (a summary.json) holds the scored result of the dataset `name`, not an
    error entry of a failed run."""
    return 'all' in summary.get(name, {})


def main(source, binary, tag, seeds):
    B = os.environ.get('XLBENCH_DATA', '.')
    for d in manifest.load():
        n = d['name']
        tsv = f'{B}/results/{source}/{n}/{n}.xl.tsv'
        if not os.path.exists(tsv):
            continue
        for s in seeds:
            od = f'{B}/results/{tag}{s}/{n}'
            os.makedirs(od, exist_ok=True)
            sp = f'{B}/results/{tag}{s}/summary.json'
            summary = json.load(open(sp)) if os.path.exists(sp) else {}
            if done(summary, n):
                continue
            out = f'{od}/{n}'
            cmd = [binary, 'cohort', 'xl-fdr', '--database', f'{B}/{d["fasta"]}', '--rescore-seed', str(s),
                   '-o', out, tsv]
            t = time.time()
            with open(f'{od}/log.txt', 'w') as log:
                rc, usage = run_measured(cmd, log)
            usage['wall_s'] = round(time.time() - t, 1)
            if rc != 0:
                r = {'error': rc}
            else:
                full = pd.read_csv(tsv, sep='\t', low_memory=False)
                co = pd.read_csv(out + '.xl.tsv', sep='\t', low_memory=False)
                join(full, co).to_csv(out + '.joined.xl.tsv', sep='\t', index=False)
                r = ev.evaluate(out + '.joined.xl.tsv', d['truth'])
                r.update(usage)
            summary[n] = r
            json.dump(summary, open(sp, 'w'), indent=1)
            a = r.get('all', {})
            print(f'{tag}{s}', n, a.get('csm', 0) - a.get('false', 0), a.get('fdp'), usage['wall_s'], flush=True)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] in ('-h', '--help'):
        print(__doc__)
        sys.exit(0)
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3], [int(s) for s in sys.argv[4:]])
