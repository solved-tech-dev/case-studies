#!/usr/bin/env python3
"""Export the pinned upstream revision, apply the host patch, then add the overlay."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('upstream', type=Path, help='Local clone of ElmerCSC/elmerfem')
    parser.add_argument('--output', type=Path, default=ROOT / 'work/source')
    args = parser.parse_args()
    upstream, output = args.upstream.resolve(), args.output.resolve()
    if output.exists():
        parser.error('Output already exists; select a new directory.')
    if output == upstream or upstream in output.parents:
        parser.error('Output must be outside the upstream source tree.')
    lock = json.loads((ROOT / 'upstream.lock.json').read_text())
    subprocess.run(['git', '-C', str(upstream), 'cat-file', '-e', lock['commit'] + '^{commit}'], check=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='elmer-prepare-', dir=output.parent) as temp:
        staging = Path(temp) / 'source'
        staging.mkdir()
        with tempfile.TemporaryFile() as archive:
            subprocess.run(['git', '-C', str(upstream), 'archive', '--format=tar', lock['commit']], stdout=archive, check=True)
            archive.seek(0)
            with tarfile.open(fileobj=archive) as tar:
                # Pinned upstream contains ordinary files and internal symbolic links.
                for member in tar.getmembers():
                    target = (staging / member.name).resolve()
                    if not target.is_relative_to(staging):
                        raise RuntimeError('Archive path outside staging directory')
                    if member.islnk() or member.isdev():
                        raise RuntimeError('Unexpected upstream archive entry')
                tar.extractall(staging)
        for name, digest in lock['baseline_files_sha256'].items():
            if hashlib.sha256((staging / name).read_bytes()).hexdigest() != digest:
                raise RuntimeError('Upstream hash mismatch: ' + name)
        patch = ROOT / 'patches/0001-elmer-xianzhikrylov-integration.patch'
        patch_env = os.environ.copy()
        for name in ('GIT_DIR', 'GIT_WORK_TREE', 'GIT_INDEX_FILE'):
            patch_env.pop(name, None)
        # The default work directory is inside the case-studies checkout. Apply
        # relative to the exported tree rather than discovering its parent repo.
        patch_env['GIT_CEILING_DIRECTORIES'] = str(staging.parent)
        for options in [['--check'], []]:
            subprocess.run(['git', 'apply', '--whitespace=nowarn', *options, str(patch)], cwd=staging, env=patch_env, check=True)
        shutil.copytree(ROOT / 'overlay', staging, dirs_exist_ok=True)
        manifest = json.loads((ROOT / 'source-manifest.json').read_text())
        for name, digest in manifest['prepared_source_sha256'].items():
            if hashlib.sha256((staging / name).read_bytes()).hexdigest() != digest:
                raise RuntimeError('Prepared source hash mismatch: ' + name)
        staging.rename(output)
    print(output)


if __name__ == '__main__':
    main()
