#!/usr/bin/env python3
"""Prepare an isolated run and check the application's linear solve records."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
MESH_FILES = ('mesh.header', 'mesh.nodes', 'mesh.elements', 'mesh.boundary')


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=['electrostatic', 'ice_refine2', 'two_balls'])
    parser.add_argument('backend', choices=['ElmerNative', 'ElmerNative-ILU1', 'XianzhiKrylov'])
    parser.add_argument('--mesh', required=True, type=Path)
    parser.add_argument('--run-dir', required=True, type=Path)
    parser.add_argument('--mesh-policy', choices=['recorded', 'custom'], default='recorded')
    parser.add_argument('--prepare-only', action='store_true')
    parser.add_argument('--validate', action='store_true', help='Independently recompute raw residuals and save solution vectors')
    parser.add_argument('--max-raw-residual', type=float, help='Optional upper bound for independently recomputed relative residual')
    args = parser.parse_args()
    if args.max_raw_residual is not None and (not args.validate or not math.isfinite(args.max_raw_residual) or args.max_raw_residual <= 0):
        parser.error('--max-raw-residual requires --validate and a finite positive threshold')
    template = ROOT / 'examples' / args.case / args.backend
    if not template.is_dir():
        parser.error('This backend variant exists only for the electrostatic case.')
    mesh, run = args.mesh.resolve(), args.run_dir.resolve()
    expected = json.loads((ROOT / 'examples/mesh-manifest.json').read_text())[args.case]['files']
    fingerprints = {}
    for name in MESH_FILES:
        path = mesh / name
        if not path.is_file():
            parser.error('Missing mesh input: ' + str(path))
        fingerprints[name] = {'sha256': sha(path), 'bytes': path.stat().st_size}
    if args.mesh_policy == 'recorded' and fingerprints != expected:
        parser.error('Mesh differs from the recorded server input. Use the matching mesh or explicitly select --mesh-policy custom.')
    if run.exists():
        parser.error('Run directory already exists; select a new directory.')
    if run == mesh or mesh in run.parents or run in mesh.parents:
        parser.error('Run and mesh directories must be separate.')
    install = Path(os.environ.get('ELMER_HOME', ROOT / 'work/install')).resolve()
    executable = install / 'bin/ElmerSolver'
    if not args.prepare_only and not executable.is_file():
        parser.error('Missing ElmerSolver; build first or set ELMER_HOME.')
    shutil.copytree(template, run)
    (run / 'mesh').mkdir()
    for name in MESH_FILES:
        (run / 'mesh' / name).symlink_to(mesh / name)
    (run / 'ELMERSOLVER_STARTINFO').write_text('case.sif\n')
    metadata = {'case': args.case, 'backend': args.backend, 'mesh_policy': args.mesh_policy,
                'mesh': fingerprints, 'validation_enabled': args.validate,
                'case_sif_sha256': sha(run / 'case.sif'), 'prepared_only': args.prepare_only}
    (run / 'run.json').write_text(json.dumps(metadata, indent=2) + '\n')
    if args.prepare_only:
        print(run)
        return
    env = os.environ.copy()
    env.update(ELMER_HOME=str(install), ELMER_LIB=str(install / 'share/elmersolver/lib'),
               ELMER_CAMPAIGN_DIR=str(run), ELMER_CAMPAIGN_VALIDATE='1' if args.validate else '0',
               ELMER_CAMPAIGN_CAPTURE_SYSTEMS='0', A010_MEMORY_REPLAY='0')
    for key, value in {'OMP_NUM_THREADS': '20', 'OMP_THREAD_LIMIT': '20', 'OMP_DYNAMIC': 'FALSE',
                       'OMP_PROC_BIND': 'spread', 'OMP_PLACES': 'cores', 'OPENBLAS_NUM_THREADS': '1',
                       'MKL_NUM_THREADS': '1'}.items():
        env.setdefault(key, value)
    libpaths = [install / 'lib/elmersolver', install / 'share/elmersolver/lib']
    for key, suffix in [('XIANZHIKRYLOV_ROOT', 'lib'), ('LINGLONGAMG_ROOT', 'lib'), ('CUDA_HOME', 'lib64')]:
        if env.get(key):
            libpaths.append(Path(env[key]) / suffix)
    env['LD_LIBRARY_PATH'] = ':'.join(map(str, libpaths)) + (':' + env['LD_LIBRARY_PATH'] if env.get('LD_LIBRARY_PATH') else '')
    metadata.update(executable_sha256=sha(executable), threads=env['OMP_NUM_THREADS'])
    start = time.monotonic()
    with (run / 'application.log').open('w') as out, (run / 'application.err').open('w') as err:
        result = subprocess.run([str(executable), 'case.sif'], cwd=run, env=env, stdout=out, stderr=err)
    metadata.update(exit_code=result.returncode, application_wall_s=time.monotonic() - start)
    records_path = run / 'linear-timings.jsonl'
    records = [json.loads(line) for line in records_path.read_text().splitlines()] if records_path.is_file() else []
    issues = []
    if result.returncode:
        issues.append('ElmerSolver returned a nonzero exit code')
    if 'ALL DONE' not in (run / 'application.log').read_text(errors='replace'):
        issues.append('Elmer completion marker is missing')
    if not records:
        issues.append('No linear solve records were produced')
    for record in records:
        if not record['returned_normally'] or record['converged'] is not True or record.get('error'):
            issues.append('Linear call failed or has no confirmed convergence: ' + str(record['call']))
        if args.backend == 'XianzhiKrylov' and record['backend'] != 'XianzhiKrylov':
            issues.append('Unexpected linear solver backend')
        if args.validate:
            residual = record.get('raw_relative_residual_l2')
            if record.get('raw_solution_finite') is not True or residual is None or not math.isfinite(residual):
                issues.append('Independent raw residual is missing or nonfinite')
            elif args.max_raw_residual is not None and residual > args.max_raw_residual:
                issues.append('Independent raw residual exceeds the requested threshold')
    expected_calls = {'electrostatic': 1, 'two_balls': 2}.get(args.case)
    if expected_calls is not None and len(records) != expected_calls:
        issues.append('Unexpected number of linear solves')
    metadata.update(prepared_only=False, linear_calls=len(records), checks_passed=not issues, issues=issues)
    (run / 'run.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(json.dumps(metadata, indent=2))
    if issues:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
