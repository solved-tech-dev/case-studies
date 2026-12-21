"""Read Gonzo resolution32 data.vtu, bisect all original edges longer than 3.5 mm.
Run with meshio and numpy. Vertex data are interpolated on each edge.
The same global edge ordering on adjacent tetrahedra makes all faces match.
"""

import itertools
import sys
from pathlib import Path

import meshio
import numpy as np

m = meshio.read(sys.argv[1])
p = m.points.astype("<f8")
v = np.column_stack(
    [m.point_data[f"boundary-concentration-{t}"] for t in (0, 15716, 86001, 172280, 251641)]
)
t = m.cells_dict["tetra"].astype("<i4")
assert (len(p), len(t)) == (99755, 492359)
region = m.cell_data_dict["subdomains"]["tetra"].ravel()
assert np.all(np.isin(region, [1, 2, 3]))
edges = np.unique(
    np.sort(np.concatenate([t[:, ij] for ij in itertools.combinations(range(4), 2)]), axis=1),
    axis=0,
)
length = np.linalg.norm(p[edges[:, 0]] - p[edges[:, 1]], axis=1)
edges = edges[np.argsort(-length, kind="stable")[: np.sum(length > 3.5)]]
mid = {tuple(pair): len(p) + j for j, pair in enumerate(edges.tolist())}


def split(tet):
    cells = [tet]
    for k, a, b in sorted(
        (mid[(a, b)], a, b) for a, b in itertools.combinations(sorted(tet), 2) if (a, b) in mid
    ):
        children = []
        for c in cells:
            if a in c and b in c:
                for e in (a, b):
                    d = c.copy()
                    d[d.index(e)] = k
                    children.append(d)
            else:
                children.append(c)
        cells = children
    return cells


def volume(x, tt):
    coords = x[tt]
    return np.linalg.det(coords[:, 1:] - coords[:, 0, None, :]) / 6


def surface(tt):
    faces = np.concatenate([tt[:, tri] for tri in itertools.combinations(range(4), 3)])
    fac, ct = np.unique(np.sort(faces, axis=1), axis=0, return_counts=True)
    assert ct.max() == 2
    return fac[ct == 1]


def boundary_counts(outer):
    be = np.concatenate([outer[:, ij] for ij in itertools.combinations(range(3), 2)])
    _, bc = np.unique(be, axis=0, return_counts=True)
    assert np.all(bc % 2 == 0)
    return dict(zip(*[v.tolist() for v in np.unique(bc, return_counts=True)]))


old_surface = surface(t)
print("original boundary edge incidences", boundary_counts(old_surface))
orig = volume(p, t)


def extend(arr):
    return np.concatenate([arr, arr[edges].mean(axis=1)])


p, v = extend(p), extend(v)
children = []
counts = []
for tet in t.tolist():
    group = split(tet)
    children.extend(group)
    counts.append(len(group))
t = np.array(children, dtype="<i4")
del children
region = np.repeat(region, counts)
vol = volume(p, t)
assert np.all(vol * np.repeat(orig, counts) > 0)
assert np.allclose(orig, np.add.reduceat(vol, np.cumsum([0] + counts[:-1])), rtol=1e-11, atol=1e-13)
assert np.isfinite(v).all() and len(p) > 200000
# A crack between adjacent cells would add unmatched triangles to the surface.
# Refine the original surface independently and require exactly that set of faces.
outer = surface(t)
expected = np.array([tri for face in old_surface.tolist() for tri in split(face)], dtype="<i4")
assert len(expected) == len(outer)
assert np.array_equal(np.unique(np.sort(expected, axis=1), axis=0), outer)
assert len(np.unique(outer)) == 55309
print("refined boundary edge incidences", boundary_counts(outer))
print("vertices, tetrahedra, volume, outer faces", len(p), len(t), abs(vol).sum(), len(outer))
with (Path("mesh.bin")).open("wb") as f:
    np.array([len(p), len(t)], dtype="<u4").tofile(f)
    p.astype("<f8").tofile(f)
    t.tofile(f)
    v.astype("<f8").tofile(f)
    region.astype("u1").tofile(f)
