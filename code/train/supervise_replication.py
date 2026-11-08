# Supervisor for 5-seed replication of selected configurations (quality gate A5/B2).
import sys, json, subprocess, time, argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.stdout.reconfigure(encoding='utf-8')
HERE = Path(__file__).resolve().parent; REV = HERE.parent.parent; DATA = REV / 'phase2' / 'data'
PY = r'D:\protein_recovery_work\gpu_env\Scripts\python.exe'
DEV = DATA / 'dev66_manifest.json'
NEW_SEEDS = (20261026, 20261027)

def arms():
    out = []
    for variant in ('pairtrack', 'base'):
        for n in (128, 1024):
            for seed in NEW_SEEDS:
                for mode in ('fullAA', 'constant'):
                    out.append((variant, n, mode, seed, 20))
    for seed in NEW_SEEDS:
        for mode in ('fullAA', 'constant'):
            out.append(('pairtrack', 1024, mode, seed, 40))
    return out

def run(a, root):
    variant, n, mode, seed, budget = a
    d = root / variant / ('train%d' % n) / ('seed%d_b%d_%s' % (seed, budget, mode))
    if (d / 'run_meta.json').exists(): return dict(arm=list(a), status='skip')
    log = d.parent / ('seed%d_b%d_%s.log' % (seed, budget, mode)); log.parent.mkdir(parents=True, exist_ok=True)
    t = time.time()
    with log.open('w', encoding='utf-8') as f:
        r = subprocess.run([PY, '-I', '-B', str(REV / 'phase2' / 'train' / 'train.py'), '--variant', variant, '--mode', mode,
                            '--train-manifest', str(DATA / ('train%d_manifest.json' % n)), '--dev-manifest', str(DEV),
                            '--seed', str(seed), '--budget', str(budget), '--out', str(d), '--device', 'cuda'], stdout=f, stderr=subprocess.STDOUT)
    return dict(arm=list(a), status='ok' if r.returncode == 0 else 'fail', returncode=r.returncode, seconds=time.time() - t, log=str(log))

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=1); ap.add_argument('--root', default=str(REV / 'phase2' / 'runs_data'))
    a = ap.parse_args(); root = Path(a.root); root.mkdir(parents=True, exist_ok=True)
    todo = arms(); print('arms', len(todo), 'workers', a.workers, flush=True); results = []
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(run, t, root): t for t in todo}
        for f in as_completed(futs):
            r = f.result(); results.append(r); print(json.dumps(r), flush=True)
            (root / 'run_manifest_replication.json').write_text(json.dumps(results, indent=2), encoding='utf-8')
    print('REPLICATION DONE', sum(1 for r in results if r['status'] == 'ok'), 'ok', sum(1 for r in results if r['status'] == 'fail'), 'failed')
