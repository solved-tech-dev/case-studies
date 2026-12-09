#!/usr/bin/env python3
"""Check published source files and bundled upstream inputs."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
def sha(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
manifest=json.loads((ROOT/'source-manifest.json').read_text())
lock=json.loads((ROOT/'upstream.lock.json').read_text())
for relative,expected in manifest['files'].items():
    path=ROOT/relative
    if not path.is_file() or sha(path)!=expected:
        raise RuntimeError(f'Published source differs from its manifest: {relative}')
for relative,expected in lock['bundled_upstream_files'].items():
    if sha(ROOT/relative)!=expected:
        raise RuntimeError(f'Bundled upstream input differs: {relative}')
print(f'Verified {len(manifest["files"])} published files and {len(lock["bundled_upstream_files"])} upstream inputs.')
