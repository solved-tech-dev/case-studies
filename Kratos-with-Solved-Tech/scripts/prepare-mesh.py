#!/usr/bin/env python3
"""Generate the exact refined MDPA inputs from the bundled upstream meshes."""
import argparse
import hashlib
import json
from pathlib import Path
from uniform_refine import refine, totals

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', type=Path, default=ROOT/'work/meshes')
parser.add_argument('--mesh', choices=['all','basic_conv_diffusion_test','source_test'], default='all')
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
manifest = json.loads((ROOT/'examples/common/mesh-manifest.json').read_text())
def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()
for name, expected in manifest.items():
    if args.mesh not in ['all', name]:
        continue
    source = ROOT/expected['source_file']
    if sha(source) != expected['source_sha256']:
        raise RuntimeError(f'Original mesh checksum mismatch: {source}')
    target = args.output/(name+'.mdpa')
    if target.exists():
        if sha(target) != expected['refined_sha256']:
            raise FileExistsError(f'Existing mesh differs from the manifest: {target}')
        print(f'Already verified: {target}', flush=True)
        continue
    text = source.read_text()
    for level in range(expected['levels']):
        text = refine(text, 'plane')
        print(f'{name}: refinement {level+1}/{expected["levels"]}', flush=True)
    temporary = target.with_suffix('.mdpa.tmp')
    temporary.write_text(text)
    actual = totals(text)
    if any(actual[k] != expected[k] for k in ['nodes','elements','conditions']):
        temporary.unlink()
        raise RuntimeError(f'Refined mesh size mismatch: {name}: {actual}')
    if sha(temporary) != expected['refined_sha256']:
        temporary.unlink()
        raise RuntimeError(f'Refined mesh checksum mismatch: {name}')
    temporary.replace(target)
    (args.output/(name+'.json')).write_text(json.dumps({**expected, 'verified':True}, indent=2)+'\n')
    print(f'Verified: {target}: {actual}', flush=True)
