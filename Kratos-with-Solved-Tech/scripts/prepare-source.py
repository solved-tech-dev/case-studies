#!/usr/bin/env python3
"""Download or reuse the pinned official Kratos release archive."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--archive', type=Path)
parser.add_argument('--output', type=Path, default=ROOT/'work/kratos-source')
args = parser.parse_args()
lock = json.loads((ROOT/'upstream.lock.json').read_text())
if args.output.exists():
    raise FileExistsError(f'Use a new source directory: {args.output}')
archive = args.archive or ROOT/'work/kratos-source.tar.gz'
if not archive.exists():
    archive.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(lock['archive_url'], headers={'User-Agent':'Kratos-with-Solved-Tech'})
    with urllib.request.urlopen(request) as response, archive.open('wb') as stream:
        while data := response.read(1024*1024):
            stream.write(data)
with archive.open('rb') as stream:
    if hashlib.file_digest(stream, 'sha256').hexdigest() != lock['archive_sha256']:
        raise RuntimeError('The source archive does not match upstream.lock.json')
args.output.mkdir(parents=True)
with tarfile.open(archive) as tar:
    members = tar.getmembers()
    prefix = members[0].name.split('/')[0]
    for member in members:
        if member.name == prefix:
            continue
        if not member.name.startswith(prefix+'/'):
            raise RuntimeError('Unexpected archive layout')
        member.name = member.name[len(prefix)+1:]
        tar.extract(member, args.output, filter='data')
print(f'Prepared {lock["version"]}: {args.output.resolve()}')
