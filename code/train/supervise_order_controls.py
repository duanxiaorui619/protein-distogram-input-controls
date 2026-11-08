# Trained controls at train1024: composition-only, position-only, and within-protein shuffled-order arms.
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
        for budget in (20, 40):
            out.append(dict(kind='comp', variant='comp', mode='comp', seed=seed, budget=budget, shuffle=False))
            out.append(dict(kind='pos', variant='pos', mode='pos', seed=seed, budget=budget, shuffle=False))
            out.append(dict(kind='shuffle_pairtrack', variant='pairtrack', mode='fullAA', seed=seed, budget=budget, shuffle=True))
            out.append(dict(kind='shuffle_base', variant='base', mode='fullAA', seed=seed, budget=budget, shuffle=True))
    return out
def run(a, root):
    tag = '%s_seed%d_e%d' % (a['kind'], a['seed'], a['budget']); d = root / tag
    if (d / 'run_meta.json').exists(): return dict(arm=a, status='skip')
    log = root / (tag + '.log'); log.parent.mkdir(parents=True, exist_ok=True); t = time.time()
    cmd = [PY, '-I', '-B', str(HERE / 'train.py'), '--variant', a['variant'], '--mode', a['mode'],
           '--train-manifest', str(DATA / 'train1024_manifest.json'), '--dev-manifest', str(DEV),
           '--seed', str(a['seed']), '--budget', str(a['budget']), '--out', str(d), '--device', 'cuda', '--eval-every', '5']
    if a['shuffle']: cmd.append('--shuffle-order')
    with log.open('w', encoding='utf-8') as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    return dict(arm=a, status='ok' if r.returncode == 0 else 'fail', returncode=r.returncode, seconds=time.time() - t, log=str(log))
if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=1); ap.add_argument('--root', default=str(REV / 'phase2' / 'runs_order_controls'))
    a = ap.parse_args(); root = Path(a.root); root.mkdir(parents=True, exist_ok=True)
    todo = arms(); print('arms', len(todo), 'workers', a.workers, flush=True); results = []
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(run, t, root): t for t in todo}
        for f in as_completed(futs):
            r = f.result(); results.append(r); print(json.dumps(r), flush=True)
            (root / 'run_manifest.json').write_text(json.dumps(results, indent=2), encoding='utf-8')
    print('ORDER CONTROLS DONE', sum(1 for r in results if r['status'] == 'ok'), 'ok', sum(1 for r in results if r['status'] == 'fail'), 'failed')
