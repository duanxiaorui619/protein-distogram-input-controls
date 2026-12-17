"""Read-only checks from the extracted archive. Uses only the four review scripts."""
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

root = Path(__file__).resolve().parent
for line in (root/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
    digest, loc = line.split('  ',1)
    p=(root/loc).resolve()
    if root not in p.parents or sha256(p.read_bytes()).hexdigest()!=digest:
        raise ValueError('Integrity check failed for '+loc)
print('Inventory verified.',flush=True)
for name in ('S1','S2','S3','S4'):
    print('\n',name,flush=True)
    subprocess.run([sys.executable,'-B','-X','utf8',str(root/name/'verify.py')],cwd=root/name,check=True)
print('\nAll four package checks passed.')
