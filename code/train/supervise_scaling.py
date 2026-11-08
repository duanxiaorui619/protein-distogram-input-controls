# Supervisor for data-scaling experiments (Phase C2) on GPU: base architecture across train128/256/512/1024.
import sys, json, subprocess, time, argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.stdout.reconfigure(encoding='utf-8')
HERE = Path(__file__).resolve().parent
REV = HERE.parent.parent
DATA = REV / 'phase2' / 'data'
SEEDS = (20261023, 20261024, 20261025)
DEV = DATA / 'dev66_manifest.json'
PY = r'D:\protein_recovery_work\gpu_env\Scripts\python.exe'

def arms(variants, sizes):
    out = []
    for variant in variants:
        for n in sizes:
            for seed in SEEDS:
                for budget in (20, 40):
                    for mode in ('fullAA', 'constant'):
                        out.append((variant, n, mode, seed, budget))
    return out

def run(a, root):
    variant, n, mode, seed, budget = a
    d = root / variant / ('train%d' % n) / ('seed%d_b%d_%s' % (seed, budget, mode))
    if (d / 'run_meta.json').exists(): return dict(arm=list(a), status='skip')
    log = d.parent / ('seed%d_b%d_%s.log' % (seed, budget, mode)); log.parent.mkdir(parents=True, exist_ok=True)
    t = time.time()
    with log.open('w', encoding='utf-8') as f:
        r = subprocess.run([PY, '-I', '-B', str(HERE / 'train.py'), '--variant', variant, '--mode', mode,
                            '--train-manifest', str(DATA / ('train%d_manifest.json' % n)), '--dev-manifest', str(DEV),
                            '--seed', str(seed), '--budget', str(budget), '--out', str(d), '--device', 'cuda'], stdout=f, stderr=subprocess.STDOUT)
    return dict(arm=list(a), status='ok' if r.returncode == 0 else 'fail', returncode=r.returncode, seconds=time.time() - t, log=str(log))

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=2)
    ap.add_argument('--variants', nargs='+', default=['base']); ap.add_argument('--sizes', nargs='+', type=int, default=[128, 256, 512, 1024])
    ap.add_argument('--root', default=str(REV / 'phase2' / 'runs_data'))
    a = ap.parse_args(); root = Path(a.root); root.mkdir(parents=True, exist_ok=True)
    todo = arms(a.variants, a.sizes); print('arms', len(todo), 'workers', a.workers, flush=True); results = []
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(run, t, root): t for t in todo}
        for f in as_completed(futs):
            r = f.result(); results.append(r); print(json.dumps(r), flush=True)
            (root / 'run_manifest.json').write_text(json.dumps(results, indent=2), encoding='utf-8')
    print('SCALING DONE', sum(1 for r in results if r['status'] == 'ok'), 'ok', sum(1 for r in results if r['status'] == 'fail'), 'failed')
