"""Inventory the historical Markdown sources delivered in the public repository."""
import argparse
import hashlib
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[2])
    root = parser.parse_args().root
    docs = {}
    for name in ('MAIN_MANUSCRIPT_SOURCE.md', 'SUPPLEMENT_INTEGRATED.md'):
        data = (root / 'docs' / name).read_bytes()
        if not data.strip():
            raise ValueError('Empty historical document: ' + name)
        docs[name] = hashlib.sha256(data).hexdigest()
    print(json.dumps(dict(historical_markdown_sha256=docs, renderer_bundled=False,
                          message="Inventory only. The original Word and PDF files are outside this checkout."), indent=2))


if __name__ == '__main__':
    main()
