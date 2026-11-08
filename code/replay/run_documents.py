"""RUN_DOCUMENTS entry: document checks/regeneration. Renderer is NOT bundled in this partial package."""
import argparse, hashlib, json, shutil, sys
from pathlib import Path

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda: f.read(1<<20), b''): h.update(b)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--root', default=str(Path(__file__).resolve().parent.parent))
    a=ap.parse_args(); root=Path(a.root).resolve()
    docs=sorted((root/'01_paper').glob('*.pdf'))+sorted((root/'01_paper').glob('*.docx'))
    res=dict(documents=[dict(path=str(p.relative_to(root)),bytes=p.stat().st_size,sha256=sha(p)) for p in docs],
             renderer_bundled=False, status='DOCUMENTS_PRESENT_RENDERER_NOT_BUNDLED',
             message='PDF/DOCX files are present and byte-identified; regenerating them requires LibreOffice Kit, which is not bundled in this partial package.')
    print(json.dumps(res,indent=2)); return 0

if __name__=='__main__':
    sys.exit(main())
