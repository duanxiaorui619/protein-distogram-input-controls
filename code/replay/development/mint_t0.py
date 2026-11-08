"""MINT T0: identity verification, input staging, fixed state files, and launch of full 20GB data hashing."""
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path

PROJ = Path(r'C:\Users\LENOVO\Documents\ChatGPT\proj')
PLAN = PROJ / 'outputs' / 'MINT_20261107_INTEGRATED_PORTABLE_CODEX'
WORK = PROJ / 'work' / 'protein_distance_study' / 'MINT_20261107_INTEGRATED_PORTABLE'
DELIV = PROJ / 'outputs' / 'MINT_20261107_INTEGRATED_PORTABLE_deliverables'
GPT = PROJ / 'outputs' / 'MINT_20261107_INTEGRATED_PORTABLE_GPT'
IN = WORK / 'input'
RUN = WORK / 'run_out'
for d in (WORK, IN, RUN, WORK / 'logs', WORK / 'current'):
    d.mkdir(parents=True, exist_ok=True)
STATE = WORK / 'STATE.json'
EVENTS = WORK / 'EVENTS.jsonl'
NEXT = WORK / 'NEXT_ACTION.txt'
HOFF = WORK / 'HANDOFF_STATE.md'
KIT = Path(r'D:/桌面/DEEPSEEK_MINT_EXECUTION_KIT_20261107.zip')
A1P = PROJ / 'outputs' / 'A1P_20261106_AUTONOMOUS_PROGRAM_deliverables'
MREV1_AUTH = PROJ / 'outputs' / 'MREV1_20261107_MATERIAL_CLOSEOUT_CODEX' / 'author_delivery' / 'MREV1_AUTHOR_REVIEW_PACKET.zip'
MREV = PROJ / 'outputs' / 'MREV_20261107_FOCUSED_REVISION_deliverables' / 'MREV_REVIEW_PACKET.zip'
Q15M = PROJ / 'work' / 'q15_review_evidence' / 'protein_Q15_HAN_model_archive_20261104_114910'
Q15R = PROJ / 'work' / 'q15_review_evidence' / 'protein_Q15_HAN_research_reproducibility_20261104_114910'
DATA_EXPECT = {
    'DATA_BUNDLE_0001.zip': (4244686736, '8fe8ab20d7586deaf3c7c51b4a128faf87f82b6bf6fcd02dfa11d9342a6483cc'),
    'DATA_BUNDLE_0002.zip': (4289112087, '5fa766c6d47c7fef5bfb9f57d22145973454641d6e422db0eeceb024c90f1366'),
    'DATA_BUNDLE_0003.zip': (4271682207, 'ccd684aae5b0c6a22415eb3ed849a6bf809861acc1f15f059ee4d687e35d854b'),
    'DATA_BUNDLE_0004.zip': (4293515047, '6bc7ef44b9ac59c679f3c373e2e6e6c5d8ad318bbf1e0b213f0728ea9d0c6cd5'),
    'DATA_BUNDLE_0005.zip': (3050060836, 'd76f429c1f5b0169a7edbe43ce665e701eb103bcca37d879abe6b57df99c6276'),
}
DATA_HASH = WORK / 'logs' / 'DATA_VOLUMES_SHA256.json'


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def event(kind, **kw):
    row = dict(at_utc=datetime.now(timezone.utc).isoformat(), event=kind, stage=kw.pop('stage', 'T0'))
    row.update(kw)
    with open(EVENTS, 'a', encoding='utf-8') as f:
        f.write(json.dumps(row, ensure_ascii=False) + '\n')
        f.flush()


def save_state(state):
    tmp = STATE.with_suffix('.tmp')
    tmp.write_text(json.dumps(state, indent=2, ensure_ascii=False), encoding='utf-8')
    tmp.replace(STATE)


def main():
    t0 = datetime.now(timezone.utc)
    if STATE.exists():
        st = json.loads(STATE.read_text(encoding='utf-8'))
        print('STATE exists, not resetting T0', st['T0'])
        return
    # verify kit outer
    kit_sha = sha(KIT)
    assert KIT.stat().st_size == 25127373 and kit_sha == '26fd6dd8e77c84e0fa15c5f64770c53c6ec45ca9c38161312012917a7132837d'
    # extract small/medium inputs
    def extract(zp, dest, prefix=None):
        dest = Path(dest)
        with zipfile.ZipFile(zp) as z:
            rows = []
            for n in z.namelist():
                if n.endswith('/'):
                    continue
                rel = n
                if prefix and n.startswith(prefix):
                    rel = n[len(prefix):]
                if prefix is None:
                    rel = '/'.join(n.split('/')[1:])
                if not rel:
                    continue
                dst = dest / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                dst.write_bytes(z.read(n))
                rows.append(dict(member=n, local=dst.relative_to(WORK).as_posix(), bytes=dst.stat().st_size,
                                 sha256=sha(dst)))
            return rows
    auth = extract(MREV1_AUTH, IN / 'author_packet')
    mrev = extract(MREV, IN / 'received_mrev')
    a1p = extract(A1P / 'MODEL_BUNDLE.zip', IN / 'a1p_model_bundle')
    # q15 archives copied (small)
    if not (IN / 'q15_model_archive').exists():
        shutil.copytree(Q15M, IN / 'q15_model_archive')
    if not (IN / 'q15_research_archive').exists():
        shutil.copytree(Q15R, IN / 'q15_research_archive')
    # kit input files
    for p in sorted((PLAN / 'input').glob('*')):
        if p.is_file():
            shutil.copy2(p, IN / ('kit_' + p.name))
    # data volume outer hash background
    if not DATA_HASH.exists():
        code = (
            "import hashlib,json,os,time,pathlib\n"
            "A=pathlib.Path(r'%s');out=pathlib.Path(r'%s')\n"
            "res={}\n"
            "for n in sorted(os.listdir(A)):\n"
            "    if not n.startswith('DATA_BUNDLE_'): continue\n"
            "    p=A/n;h=hashlib.sha256()\n"
            "    t=time.time()\n"
            "    with open(p,'rb') as f:\n"
            "        for b in iter(lambda:f.read(1<<22),b''): h.update(b)\n"
            "    res[n]=dict(bytes=p.stat().st_size,sha256=h.hexdigest(),seconds=round(time.time()-t,2))\n"
            "    print(n,res[n]['sha256'][:16],flush=True)\n"
            "out.write_text(json.dumps(res,indent=2))\n" % (str(A1P), str(DATA_HASH)))
        log = open(WORK / 'logs' / 'data_hash.log', 'w', encoding='utf-8')
        proc = subprocess.Popen([sys.executable, '-c', code], stdout=log, stderr=subprocess.STDOUT,
                                creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        event('DATA_HASH_START', pid=proc.pid, volumes=5)
    # state
    state = dict(batch='MINT_20261107_INTEGRATED_PORTABLE', work_order='MINT-CODEX-20261107',
                 T0=t0.isoformat(), T0_epoch=t0.timestamp(),
                 executor='DeepSeek Harness', stage='T0', stage_status=dict(T0='IN_PROGRESS'),
                 resources=dict(wall_s=0, forwards=0, gpu_seconds=0, new_training=0, new_optimization=0,
                                new_screening=0, bootstrap_replays=0, downloads_bytes=0, added_files_bytes=0),
                 failures=0, technical_repairs=0, verified_artifacts={}, blockers=[], next_action='T0 finish then T1',
                 inputs=dict(kit=dict(bytes=KIT.stat().st_size, sha256=kit_sha),
                             mrev1_author=dict(bytes=MREV1_AUTH.stat().st_size, sha256=sha(MREV1_AUTH), files=len(auth)),
                             received_mrev=dict(bytes=MREV.stat().st_size, sha256=sha(MREV), files=len(mrev)),
                             a1p_model=dict(bytes=(A1P / 'MODEL_BUNDLE.zip').stat().st_size,
                                            sha256=sha(A1P / 'MODEL_BUNDLE.zip'), files=len(a1p)),
                             data_volumes_expected=DATA_EXPECT),
                 budgets=dict(wall_limit_s=259200, final_pack_reserve_s=7200, forward_limit=90, bootstrap_replay_limit_per_family=3,
                              cpu_tasks=4, downloads_limit_bytes=8 * 1024 ** 3, added_files_limit_bytes=3 * 1024 ** 3))
    save_state(state)
    NEXT.write_text('T0: wait/verify DATA_VOLUMES_SHA256.json; check author packet manuscript members; then T1 build S16.\n',
                    encoding='utf-8')
    HOFF.write_text('# HANDOFF_STATE\n\n- T0 started, inputs extracted, data-volume hash job launched.\n- Next: verify data hashes, inventory author packet, then T1.\n',
                    encoding='utf-8')
    event('T0_START', kit_sha=kit_sha, mrev1_auth_sha=sha(MREV1_AUTH), a1p_model_sha=sha(A1P / 'MODEL_BUNDLE.zip'))
    # print inventory summary
    print(json.dumps(dict(t0=state['T0'], kit_sha=kit_sha,
                          mrev1_author=[MREV1_AUTH.stat().st_size, sha(MREV1_AUTH)],
                          received_mrev=[MREV.stat().st_size, sha(MREV)],
                          a1p_model=[(A1P / 'MODEL_BUNDLE.zip').stat().st_size, sha(A1P / 'MODEL_BUNDLE.zip')],
                          extracted=dict(author=len(auth), mrev=len(mrev), a1p=len(a1p))), indent=2))
    for r in auth:
        if r['member'].lower().endswith(('.md', '.csv', '.json')):
            print('AUTH', r['member'], r['bytes'])


if __name__ == '__main__':
    main()
