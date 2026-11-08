# Update-matched learning curve: train128 for 160/320 epochs (same updates as train1024 e20/e40).
import sys, json, subprocess, time, argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.stdout.reconfigure(encoding='utf-8')
HERE = Path(__file__).resolve().parent; REV = HERE.parent.parent; DATA = REV / 'phase2' / 'data'
PY = r'D:\protein_recovery_work\gpu_env\Scripts\python.exe'; DEV = DATA / 'dev66_manifest.json'
SEEDS = (20261023, 20261024, 20261025)
def arms():
    out = []
    for seed in SEEDS:
        for mode in ('fullAA', 'constant'):
            out.append(('pairtrack', 160, mode, seed))
            out.append(('pairtrack', 320, mode, seed))
            out.append(('base', 160, mode, seed))
    return out
def run(a, root):
    variant, budget, mode, seed = a
    d = root / ('%s_e%d_seed%d_%s' % (variant, budget, seed, mode))
    if (d / 'run_meta.json').exists(): return dict(arm=list(a), status='skip')
    log = root / ('%s_e%d_seed%d_%s.log' % (variant, budget, seed, mode)); log.parent.mkdir(parents=True, exist_ok=True); t = time.time()
    with log.open('w', encoding='utf-8') as f:
        r = subprocess.run([PY, '-I', '-B', str(HERE / 'train.py'), '--variant', variant, '--mode', mode,
                            '--train-manifest', str(DATA / 'train128_manifest.json'), '--dev-manifest', str(DEV),
                            '--seed', str(seed), '--budget', str(budget), '--out', str(d), '--device', 'cuda', '--eval-every', '5', '--save-best'],
                           stdout=f, stderr=subprocess.STDOUT)
    return dict(arm=list(a), status='ok' if r.returncode == 0 else 'fail', returncode=r.returncode, seconds=time.time() - t, log=str(log))
if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=1); ap.add_argument('--root', default=str(REV / 'phase2' / 'runs_update'))
    a = ap.parse_args(); root = Path(a.root); root.mkdir(parents=True, exist_ok=True)
    todo = arms(); print('arms', len(todo), 'workers', a.workers, flush=True); results = []
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(run, t, root): t for t in todo}
        for f in as_completed(futs):
            r = f.result(); results.append(r); print(json.dumps(r), flush=True)
            (root / 'run_manifest.json').write_text(json.dumps(results, indent=2), encoding='utf-8')
    print('UPDATE-MATCHED DONE', sum(1 for r in results if r['status'] == 'ok'), 'ok', sum(1 for r in results if r['status'] == 'fail'), 'failed')

