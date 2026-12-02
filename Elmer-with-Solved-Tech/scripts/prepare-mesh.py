#!/usr/bin/env python3
"""Generate the A010 base grid or refine the original official two-ball mesh."""
import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = json.loads((ROOT / 'examples/mesh-manifest.json').read_text())
FILES = ('mesh.header', 'mesh.nodes', 'mesh.elements', 'mesh.boundary')


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def verify(directory, expected):
    for name, info in expected.items():
        path = directory / name
        if not path.is_file():
            raise RuntimeError('Missing generated mesh input: ' + str(path))
        if sha(path) != info['sha256'] or path.stat().st_size != info['bytes']:
            raise RuntimeError('Mesh hash mismatch: ' + str(path))


def verify_refinement(original, mesh):
    old_header = list(map(int, (original / 'mesh.header').read_text().splitlines()[0].split()))
    header = list(map(int, (mesh / 'mesh.header').read_text().splitlines()[0].split()))
    if header != [MANIFEST['two_balls']['nodes'], old_header[1] * 64, old_header[2] * 16]:
        raise RuntimeError('Unexpected refined node or element counts')
    old_bodies = Counter(line.split()[1] for line in (original / 'mesh.elements').open())
    bodies = Counter(line.split()[1] for line in (mesh / 'mesh.elements').open())
    if bodies != {key: value * 64 for key, value in old_bodies.items()}:
        raise RuntimeError('Refinement changed body labels')

    def boundaries(directory):
        counts, nodes = Counter(), {}
        for line in (directory / 'mesh.boundary').open():
            fields = line.split()
            counts[fields[1]] += 1
            for node in fields[5:]:
                nodes.setdefault(int(node), set()).add(fields[1])
        bounds = {tag: [math.inf] * 3 + [-math.inf] * 3 for tag in counts}
        for line in (directory / 'mesh.nodes').open():
            fields = line.split()
            for tag in nodes.get(int(fields[0]), ()):
                for axis, coordinate in enumerate(map(float, fields[2:5])):
                    bounds[tag][axis] = min(bounds[tag][axis], coordinate)
                    bounds[tag][axis + 3] = max(bounds[tag][axis + 3], coordinate)
        return counts, bounds

    old_counts, old_bounds = boundaries(original)
    counts, bounds = boundaries(mesh)
    if counts != {key: value * 16 for key, value in old_counts.items()}:
        raise RuntimeError('Refinement changed boundary labels')
    if not all(math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)
               for tag in old_bounds for a, b in zip(old_bounds[tag], bounds[tag])):
        raise RuntimeError('Refinement changed boundary geometry bounds')
    actual = {name: {'sha256': sha(mesh / name), 'bytes': (mesh / name).stat().st_size} for name in FILES}
    record = {'nodes': header[0], 'bulk_elements': header[1], 'boundary_elements': header[2],
              'body_counts': dict(bodies), 'boundary_counts': dict(counts),
              'boundary_bounds': bounds, 'files': actual,
              'matches_recorded_mesh': actual == MANIFEST['two_balls']['files'],
              'physical_refinement_checks_passed': True}
    (mesh / 'generated-mesh.json').write_text(json.dumps(record, indent=2) + '\n')
    print('Generated mesh matches recorded bytes:', record['matches_recorded_mesh'])
    if not record['matches_recorded_mesh']:
        print('Use --mesh-policy custom for this generated mesh; recorded runs require the archived input.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['ice_refine2', 'two_balls_original', 'two_balls_refine2'])
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--original', type=Path, help='Original CapacitanceOfTwoBalls directory')
    parser.add_argument('--archive', type=Path, help='Previously downloaded official tutorials-GUI-files.tar.gz')
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists():
        parser.error('Output already exists; select a new directory.')
    if args.mode == 'two_balls_refine2' and not args.original:
        parser.error('--original is required')
    install = Path(os.environ.get('ELMER_HOME', ROOT / 'work/install')).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='elmer-mesh-', dir=output.parent) as temp:
        stage = Path(temp)
        mesh = stage / 'mesh'
        if args.mode == 'two_balls_original':
            record = MANIFEST['two_balls']['original_tutorial']
            archive = args.archive.resolve() if args.archive else stage / 'tutorials-GUI-files.tar.gz'
            if not args.archive:
                urllib.request.urlretrieve(record['url'], archive)
            if sha(archive) != record['archive_sha256']:
                raise RuntimeError('Tutorial archive differs from the pinned server archive; obtain the matching original mesh from the case provider.')
            mesh.mkdir()
            with tarfile.open(archive) as tar:
                for name in FILES:
                    members = [member for member in tar.getmembers() if member.name.endswith('/CapacitanceOfTwoBalls/' + name) or member.name == 'CapacitanceOfTwoBalls/' + name]
                    if len(members) != 1 or not members[0].isfile():
                        raise RuntimeError('Missing or ambiguous tutorial mesh member: ' + name)
                    with tar.extractfile(members[0]) as source, (mesh / name).open('wb') as target:
                        shutil.copyfileobj(source, target)
            verify(mesh, record['original_files'])
        elif args.mode == 'ice_refine2':
            shutil.copyfile(ROOT / 'examples/ice_refine2/rectangle.grd', stage / 'rectangle.grd')
            with (stage / 'generation.log').open('w') as log:
                subprocess.run([str(install / 'bin/ElmerGrid'), '1', '2', 'rectangle.grd', '-out', 'mesh'], cwd=stage, stdout=log, stderr=subprocess.STDOUT, check=True)
            verify(mesh, MANIFEST['ice_refine2']['files'])
        else:
            original = args.original.resolve()
            verify(original, MANIFEST['two_balls']['original_tutorial']['original_files'])
            # A real input directory prevents SaveMesh output from entering the original tutorial tree.
            (stage / 'original').mkdir()
            for name in FILES:
                (stage / 'original' / name).symlink_to(original / name)
            sif = '''Header
  Mesh DB "." "original"
End
Simulation
  Coordinate System = Cartesian
  Simulation Type = Steady State
  Steady State Max Iterations = 1
  Mesh Levels = 3
  Output Intervals = 0
  Max Output Level = 5
End
Body 1
  Equation = 1
End
Body 2
  Equation = 1
End
Equation 1
  Active Solvers(1) = 1
End
Solver 1
  Equation = Mesh preparation
  Procedure = "SaveMesh" "SaveMesh"
  No Matrix = Logical True
  Save Mesh = Logical True
  Save All Timesteps = Logical False
  Mesh Name = File "mesh"
  Save Mesh Directory = File "./"
End
Boundary Condition 1
  Target Boundaries(1) = 1
End
Boundary Condition 2
  Target Boundaries(1) = 2
End
Boundary Condition 3
  Target Boundaries(1) = 3
End
'''
            (stage / 'case.sif').write_text(sif)
            env = os.environ.copy()
            env.update(ELMER_HOME=str(install), ELMER_LIB=str(install / 'share/elmersolver/lib'),
                       ELMER_CAMPAIGN_DIR=str(stage), ELMER_CAMPAIGN_VALIDATE='0',
                       ELMER_CAMPAIGN_CAPTURE_SYSTEMS='0', A010_MEMORY_REPLAY='0')
            env['LD_LIBRARY_PATH'] = str(install / 'lib/elmersolver') + ':' + env.get('LD_LIBRARY_PATH', '')
            with (stage / 'generation.log').open('w') as log:
                subprocess.run([str(install / 'bin/ElmerSolver'), 'case.sif'], cwd=stage, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
            # Builds can produce a different serialization or node ordering.
            # Preserve strict recorded hashes in run-case.py and check the
            # generated mesh's refinement, labels and boundary bounds here.
            verify_refinement(original, mesh)
        mesh.rename(output)
        if (stage / 'generation.log').exists():
            shutil.copyfile(stage / 'generation.log', output / 'generation.log')
    print(output)


if __name__ == '__main__':
    main()
