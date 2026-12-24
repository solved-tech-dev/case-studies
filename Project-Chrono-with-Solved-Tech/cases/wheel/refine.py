"""Refine the linear corner mesh used by Chrono's Abaqus reader."""

from pathlib import Path
import numpy as np
from itertools import combinations

import sys

source = Path(sys.argv[1])
target = Path(sys.argv[2])
target.mkdir(exist_ok=True, parents=True)
points, cells, sets = {}, [], {}
for line in source.read_text().splitlines():
    if line.startswith("*"):
        mode = line.split(",")[0]
        if mode == "*NSET":
            name = line.split("NSET=")[1].split(",")[0]
            sets[name] = set()
    elif mode == "*NODE":
        i, *coords = line.split(",")
        points[int(i)] = list(map(float, coords))
    elif mode == "*ELEMENT":
        cells.append(list(map(int, line.split(",")[1:5])))
    elif mode == "*NSET":
        sets[name].update(int(x) for x in line.split(",") if x.strip())
ids, index = np.unique(np.asarray(cells), return_inverse=True)
x = np.array([points[i] for i in ids])
t = index.reshape(-1, 4).astype(np.int32)
tags = {name: np.isin(ids, list(nodes)) for name, nodes in sets.items()}


def det(coords, tet):
    a, b, c, d = (coords[col] for col in tet.T)
    return np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a)


def split(x, t, tags):
    n = len(x)
    keys = []
    for i, j in combinations(range(4), 2):
        p, q = t[:, i], t[:, j]
        keys.append(np.minimum(p, q).astype(np.int64) * n + np.maximum(p, q))
    edges, idx = np.unique(keys, return_inverse=True)
    u, v = np.divmod(edges, n)
    coords = np.vstack((x, (x[u] + x[v]) / 2))
    marks = {key: np.r_[mask, mask[u] & mask[v]] for key, mask in tags.items()}
    a, b, c, d = t.T
    ab, ac, ad, bc, bd, cd = idx.reshape(6, -1).astype(np.int32) + n
    parts = [(a, ab, ac, ad), (b, ab, bc, bd), (c, ac, bc, cd), (d, ad, bd, cd)]
    # Use the shortest internal diagonal of the central octahedron.
    pairs = [(ab, cd), (ac, bd), (ad, bc)]
    k = np.argmin(
        [np.sum((coords[p] - coords[q]) ** 2, axis=1) for p, q in pairs], axis=0
    )
    first, second = zip(*pairs)
    p, q = np.choose(k, first), np.choose(k, second)
    ring = [np.choose((k + i) % 3, sides) for sides in (first, second) for i in (1, 2)]
    parts.extend((p, q, ring[i - 1], ring[i]) for i in range(4))
    parent = det(x, t)
    children = []
    for part in parts:
        sub = np.column_stack(part)
        vol = det(coords, sub)
        assert np.allclose(np.abs(vol * 8 / parent), 1, atol=1e-9, rtol=1e-9)
        flip = vol * parent < 0
        sub[flip, :2] = sub[flip, 1::-1]
        children.append(sub)
    return coords, np.vstack(children), marks


for level in range(3):
    # Only exterior triangles of the pressure patch carry a load.
    # Chrono maps Abaqus corner indices (0,1,2,3) to (3,1,2,0).
    candidates = []
    pressure = tags["BC_SURF"][t]
    for side, opposite in enumerate((3, 1, 2, 0)):
        cols = [i for i in range(4) if i != opposite]
        elems = np.flatnonzero(pressure[:, cols].all(axis=1))
        tri = np.sort(t[elems][:, cols], axis=1)
        candidates.append(np.column_stack((elems, np.full(len(elems), side), tri)))
    records = np.vstack(candidates)
    _, idx, counts = np.unique(
        records[:, 2:], axis=0, return_index=True, return_counts=True
    )
    assert max(counts) <= 2
    boundary = records[idx[counts == 1], :2]
    faces = len(boundary)
    print("boundary faces", faces, flush=True)

    if level == 0:
        original = faces
    assert faces == original * 4**level
    print(
        level,
        "nodes",
        len(x),
        "tet",
        len(t),
        "pressure_faces",
        faces,
        "rim",
        tags["BC_RIMTIRE"].sum(),
        flush=True,
    )
    if level == 2:
        np.savetxt(target / "wheel2.faces", boundary, fmt="%d %d")
        with (target / "wheel2.INP").open("w") as out:
            out.write("*NODE, NSET=NSET1\n")
            np.savetxt(
                out,
                np.column_stack((np.arange(1, len(x) + 1), x)),
                fmt="%d,%.16g,%.16g,%.16g",
            )
            out.write("*ELEMENT,TYPE=C3D4,ELSET=PART1_EG1\n")
            np.savetxt(
                out,
                np.column_stack((np.arange(1, len(t) + 1), t + 1)),
                fmt="%d,%d,%d,%d,%d",
            )
            for name, mask in tags.items():
                out.write(f"*NSET,NSET={name},INSTANCE=PART1-1\n")
                subset = np.flatnonzero(mask) + 1
                for i in range(0, len(subset), 16):
                    out.write(",".join(map(str, subset[i : i + 16])) + "\n")
    if level < 2:
        x, t, tags = split(x, t, tags)
