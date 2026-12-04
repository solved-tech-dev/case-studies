#!/usr/bin/env python3
"""Generate real refined SPE10 inputs; OCP still assembles every matrix.

Preserve the original physics and time-control keywords. Only DIMENS, cell
sizes, well locations/perforations, METHOD and explicitly requested TSTEP change.
"""
import argparse
import hashlib
import json
import re
import shutil
from pathlib import Path

def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def property_values(path, keyword, count):
    values = []
    for line in path.read_text().splitlines():
        for token in line.split('--', 1)[0].replace('/', ' ').split():
            if token.upper() == keyword.upper():
                continue
            repeats, value = token.split('*', 1) if '*' in token else ('1', token)
            float(value)
            values.extend([value] * int(repeats))
    if len(values) != count:
        raise ValueError(f'{path}: expected {count}, found {len(values)}')
    return values

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('original', type=Path, help='complete original directory with spe10.data and INCLUDE files')
    parser.add_argument('destination', type=Path)
    parser.add_argument('--factors', type=int, nargs='+', default=[1, 2, 3, 4, 5])
    parser.add_argument('--method', choices=['FIM', 'IMPEC'], default='FIM')
    parser.add_argument('--steps', default='3*0.001', help='Eclipse TSTEP values in days, or original')
    parser.add_argument('--reuse-properties', type=Path, help='optional existing rN property inputs; requires --reuse-parent')
    parser.add_argument('--reuse-parent', type=Path, help='original parent used to generate reused properties; must be byte-identical')
    args = parser.parse_args()
    base, dest = args.original.resolve(), args.destination.resolve()
    original = (base/'spe10.data').read_text()
    nx, ny, nz = 60, 220, 85
    if not re.search(r'DIMENS\s+60\s+220\s+85\s*/', original):
        raise ValueError('Expected original SPE10 60 x 220 x 85')
    includes = re.findall(r'(?im)^INCLUDE\s+([^/\s]+)\s*/', original)
    for item in includes:
        if not (base/item).is_file():
            raise FileNotFoundError(base/item)
    properties = ('poro', 'permx', 'permy', 'permz')
    hashes = {name+'.inc': digest(base/(name+'.inc')) for name in properties}
    if args.reuse_properties:
        if not args.reuse_parent or any(digest(args.reuse_parent/name) != checksum for name, checksum in hashes.items()):
            raise ValueError('Reused property parent must match all four original property files exactly')
    dest.mkdir(parents=True, exist_ok=True)
    records = []
    for r in args.factors:
        if r not in range(1, 6):
            raise ValueError('Supported factors: 1 through 5')
        folder = dest/f'r{r}'
        folder.mkdir()
        deck = re.sub(r'(DIMENS\s+)60\s+220\s+85\s*/', lambda m: m[1]+f'{nx*r} {ny*r} {nz*r} /', original, count=1)
        deck = re.sub(r'(?m)^(D[XYZ])(\s+)([0-9.eE+-]+)', lambda m: f'{m[1]}{m[2]}{float(m[3])/r:.17g}', deck)
        deck, hits = re.subn(r'(?m)^\s*5\s+85\s+2\s+5\s*/', f' 5 {85*r} 2 5 /', deck)
        if hits != 1:
            raise ValueError('Unexpected WELLDIMS')
        lines, section, wells = [], None, {}
        for line in deck.splitlines():
            key = line.strip()
            if key in ('WELSPECS', 'COMPDAT'):
                section = key
            elif section and key == '/':
                section = None
            elif section and key and not key.startswith('--'):
                fields = key.split()
                if fields[0] in ('I1', 'P1', 'P2', 'P3', 'P4'):
                    if section == 'WELSPECS':
                        old = [int(fields[2]), int(fields[3])]
                        fields[2:4] = [str((i-1)*r+r//2+1) for i in old]
                        wells[fields[0]] = {'parent_ij': old, 'refined_ij': list(map(int, fields[2:4]))}
                    else:
                        if fields[1] != '2*':
                            raise ValueError('Unexpected COMPDAT location')
                        fields[2:4] = [str((int(fields[2])-1)*r+1), str(int(fields[3])*r)]
                    line = ' '.join(fields)
            lines.append(line)
        deck = '\n'.join(lines)+'\n'
        deck, hits = re.subn(r'(?m)^(?:FIM|IMPEC)\s*$', args.method, deck)
        if hits != 1:
            raise ValueError('Expected one METHOD selection')
        if args.steps != 'original':
            if not re.fullmatch(r'[0-9.eE+*\s-]+', args.steps):
                raise ValueError('Invalid TSTEP')
            deck = re.split(r'(?m)^TSTEP\b', deck, maxsplit=1)[0]+f'TSTEP\n{args.steps}\n/\n\nEND\n'
        (folder/'spe10.data').write_text(deck)
        for item in includes:
            if item not in hashes:
                shutil.copyfile(base/item, folder/item)
        records.append({'r': r, 'dimensions': [nx*r, ny*r, nz*r], 'geometric_cells': nx*ny*nz*r**3, 'method': args.method, 'steps_days': args.steps, 'well_mapping': wells, 'cell_size_ft': [20/r, 10/r, 2/r]})
    for name in properties:
        values = None if args.reuse_properties else property_values(base/(name+'.inc'), name, nx*ny*nz)
        for record in records:
            r = record['r']
            output = dest/f'r{r}'/(name+'.inc')
            if args.reuse_properties:
                output.symlink_to((args.reuse_properties/f'r{r}'/(name+'.inc')).resolve(strict=True))
            else:
                with output.open('w') as stream:
                    stream.write(name.upper()+'\n')
                    for k in range(nz):
                        for _ in range(r):
                            for j in range(ny):
                                row = values[(k*ny+j)*nx:(k*ny+j+1)*nx]
                                text = ' '.join(v if r == 1 else f'{r}*{v}' for v in row)+'\n'
                                for _ in range(r):
                                    stream.write(text)
                    stream.write('/\n')
    metadata = {'original': str(base), 'original_deck_sha256': digest(base/'spe10.data'), 'parent_property_sha256': hashes, 'property_rule': 'piecewise constant parent; x fastest', 'well_rule': 'central child in x/y (upper index for even r), all vertical children; original rate/BHP controls and radius preserved', 'matrix_generation': 'only by OpenCAEPoro at runtime', 'cases': records}
    (dest/'inputs.json').write_text(json.dumps(metadata, indent=2)+'\n')
    print(json.dumps(metadata, indent=2))

if __name__ == '__main__':
    main()
