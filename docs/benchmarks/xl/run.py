"""run.py TAG ANDES [extra andes args...]: search every dataset of datasets.json found under
$XLBENCH_DATA, score it against its truth, and write $XLBENCH_DATA/results/TAG/summary.json.
ONLY=name1,name2 restricts the datasets, and XLBENCH_DATASETS=heldout.json runs the held-out
list instead (manifest.py). Thermo .raw input needs an andes built with --features thermo and
the .NET 8 runtime (DOTNET_ROOT). Each dataset's entry also records the search's wall time,
taken when the andes process ends and before its result is scored, and its CPU time (user +
system) and peak resident memory, read from the child process's resource usage."""
import json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import eval as ev
import manifest


def run_measured(cmd, log):
    """Run cmd with its output in log; return (exit code, {cpu_s, max_rss_mb}) of that process."""
    if not hasattr(os, 'wait4'):
        return subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode, {}
    p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
    _, status, ru = os.wait4(p.pid, 0)
    p.returncode = os.waitstatus_to_exitcode(status)
    rss_bytes = ru.ru_maxrss if sys.platform == 'darwin' else ru.ru_maxrss * 1024
    return p.returncode, {'cpu_s': round(ru.ru_utime + ru.ru_stime, 1), 'max_rss_mb': round(rss_bytes / 2**20, 1)}


def main(tag, binary, extra):
    B = os.environ.get('XLBENCH_DATA', '.')
    os.makedirs(f'{B}/results/{tag}', exist_ok=True)
    summary_path = f'{B}/results/{tag}/summary.json'
    summary = json.load(open(summary_path)) if os.path.exists(summary_path) else {}
    for d in manifest.load():
        raw = f'{B}/raw/{d["raw"]}'
        if not os.path.exists(raw):
            continue
        out = f'{B}/results/{tag}/{d["name"]}'
        os.makedirs(out, exist_ok=True)
        xl = d['xl'] + os.environ.get('XL_SITES', '')
        cmd = [binary, '--spectrum', raw, '--database', f'{B}/{d["fasta"]}', '--xl', xl,
               '--output-pin', f'{out}/{d["name"]}.pin'] + d.get('args', []) + extra
        t = time.time()
        with open(f'{out}/log.txt', 'w') as log:
            rc, usage = run_measured(cmd, log)
        usage['wall_s'] = round(time.time() - t, 1)
        if rc != 0:
            summary[d['name']] = {'error': rc}
            print(d['name'], 'FAILED', rc, flush=True)
            json.dump(summary, open(summary_path, 'w'), indent=1)
            continue
        r = ev.evaluate(f'{out}/{d["name"]}.xl.tsv', d['truth'])
        r.update(usage)
        summary[d['name']] = r
        print(d['name'], json.dumps(r), flush=True)
        json.dump(summary, open(summary_path, 'w'), indent=1)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] in ('-h', '--help'):
        print(__doc__)
        sys.exit(0)
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
