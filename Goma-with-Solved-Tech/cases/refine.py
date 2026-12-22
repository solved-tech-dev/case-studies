"""Uniform Q2 refinement of GUTS meshes, boundary sets and initial fields."""

import sys
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file

out = Path(sys.argv[1])
case = out.name
file = {"roll": "roll.exoII", "plating": "plating.exoII", "film": "mesh.exoII"}[case]
s = int(sys.argv[2])
if not 1 <= s <= 32:
    raise ValueError("expected subdivisions in [1,32]")
f = netcdf_file(out / file, "r", mmap=False)


def read(k):
    return f.variables[k][:].copy()


def group(prefix):
    return [
        read(prefix + str(i + 1)).astype(int) - 1
        for i in range(f.dimensions["num_el_blk"])
    ]


xyz = (
    read("coord").T
    if "coord" in f.variables
    else np.column_stack([read("coordx"), read("coordy")])
)
blocks = group("connect")
conn = np.vstack(blocks)
ne, npe = conn.shape
q = 2 if npe == 9 else 1
assert npe in (4, 9) and xyz.shape[1] == 2
L = s * q
M = L + 1
# Local u right and v up. Use canonical edge keys shared by neighboring quadrilaterals.
order = np.array(
    [[0, 0], [q, 0], [q, q], [0, q]]
    + ([[1, 0], [q, 1], [1, q], [0, 1], [1, 1]] if q == 2 else [])
)
edge = np.arange(M * M).reshape(M, M)
edges = np.stack([edge[0, :], edge[:, -1], edge[-1, ::-1], edge[::-1, 0]])
grid = np.arange(ne * M * M, dtype=np.int64).reshape(ne, -1)
old_n = len(xyz)
grid += old_n + 1
u, v = order.T
grid[:, v * s * M + u * s] = conn
a = conn[:, :4]
b = np.roll(a, -1, axis=1)
ek = np.minimum(a, b) * old_n + np.maximum(a, b)
keys, ident = np.unique(ek, return_inverse=True)
ident = ident.reshape(a.shape)
for j in range(4):
    for k in range(1, L):
        if 2 * k == L and q == 2:
            continue
        grid[:, edges[j, k]] = (
            old_n
            + 1
            + ne * M * M
            + ident[:, j] * M
            + np.where(a[:, j] < b[:, j], k, L - k)
        )
uniq, first, rev = np.unique(grid.ravel(), return_index=True, return_inverse=True)
assert np.array_equal(uniq[:old_n], np.arange(old_n))
# group new nodes locally
remap = np.argsort(np.argsort(first))
grid = remap[rev.ravel()].reshape(ne, -1)
first = np.sort(first)
mapping = remap[:old_n]
nn = len(first)


def basis(x):
    return np.stack(
        [1 - x, x]
        if q == 1
        else [(1 - x) * (1 - 2 * x), 4 * x * (1 - x), x * (2 * x - 1)],
        axis=-1,
    )


ly, lx = np.indices((M, M)).reshape(2, -1) / L
N = basis(lx)[:, u] * basis(ly)[:, v]


def interp(z, basis=N):
    flat = (z[conn] @ basis.T).ravel()
    vals = flat[first]
    assert np.allclose(vals[grid.ravel()], flat, atol=1e-10)
    return vals


coords = np.stack([interp(z) for z in xyz.T], axis=1)
assert np.allclose(coords[mapping], xyz)
sy, sx = np.indices((s, s)).reshape(2, -1)
ids = (sy[:, None] * q + v) * M + sx[:, None] * q + u
fine = grid[:, ids].reshape(-1, npe)
assert len(fine) == ne * s * s
d1 = coords[fine[:, 1]] - coords[fine[:, 0]]
d2 = coords[fine[:, 3]] - coords[fine[:, 0]]
det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
print(
    "mesh",
    case,
    s,
    nn,
    len(fine),
    "min corner det",
    det.min(),
    "negative",
    (det <= 0).sum(),
)
assert det.min() > 0
node_sets = []
for j, nid in enumerate(read("ns_prop1"), 1):
    sel = read(f"node_ns{j}") - 1
    flag = np.zeros(old_n, bool)
    flag[sel] = True
    nodes = [mapping[sel], grid[flag[conn].all(axis=1)].ravel()]
    for k in range(4):
        on = flag[a[:, k]] & flag[b[:, k]]
        if q == 2:
            on &= flag[conn[:, 4 + k]]
        nodes.append(grid[on][:, edges[k]].ravel())
    node_sets.append(np.unique(np.concatenate(nodes)).astype("i") + 1)
sides = []
for j, sid in enumerate(read("ss_prop1"), 1):
    el = read(f"elem_ss{j}") - 1
    side = read(f"side_ss{j}") - 1
    assert np.all((side >= 0) & (side < 4))
    sub = np.arange(s * s).reshape(s, s)
    side_map = np.stack([sub[0], sub[:, -1], sub[-1, ::-1], sub[::-1, 0]])
    sides.append(
        ((el[:, None] * s * s + side_map[side] + 1).ravel(), np.repeat(side + 1, s))
    )
if case == "film":
    displ = [interp(read("vals_nod_var" + str(i))[-1]) for i in (1, 2)]
if case == "roll":

    def mask(n, whole, separate):
        # U,V,DX,DY,P,DX_RS,DY_RS in Goma variable order
        mask = np.zeros((n, 7), bool)
        mask[np.unique(separate[1]), :2] = True
        mask[:, 2:4] = True
        mask[whole[:, :4].ravel(), 4] = True
        mask[np.unique(separate[0]), 5:] = True
        return mask

    v0 = mask(old_n, conn, blocks)
    y0 = np.zeros(v0.shape)
    y0[v0] = np.loadtxt(out / "contin.dat", max_rows=int(v0.sum()))
    assert v0.sum() == 2710
    v1 = mask(nn, fine, np.split(fine, [len(blocks[0]) * s * s]))
    vals = np.zeros(v1.shape)
    for j in range(7):
        samples = y0[:, j]
        if j == 4:
            # pressure uses the four corners
            P = np.stack(
                [(1 - lx) * (1 - ly), lx * (1 - ly), lx * ly, (1 - lx) * ly], axis=1
            )
            z = samples[conn[:, :4]] @ P.T
        else:
            z = samples[conn] @ N.T
        active = v0[conn, j].all(axis=1)[:, None] if j != 4 else np.ones((ne, 1), bool)
        valid = active & v1[grid, j]
        vals[grid[valid], j] = z[valid]
        assert np.allclose(vals[grid[valid], j], z[valid], rtol=1e-8, atol=1e-8)
    assert np.allclose(vals[mapping][v0], y0[v0])
    np.savetxt(out / "contin.dat", vals[v1], fmt="% .16e", footer=" oy !", comments="")
    print("roll dofs", v1.sum(), "max", abs(vals).max(axis=0))


def write(path, restart):
    with netcdf_file(path, "w", version=2) as g:
        g.title = "Goma refined " + case
        g.api_version = np.float32(5.22)
        g.version = np.float32(5.22)
        g.floating_point_word_size = np.int32(8)
        g.file_size = np.int32(1)
        g.createDimension("time_step", None)
        for k, m in dict(
            len_string=33,
            len_line=81,
            four=4,
            num_dim=2,
            num_nodes=nn,
            num_elem=len(fine),
            num_el_blk=len(blocks),
            num_node_sets=len(node_sets),
            num_side_sets=len(sides),
        ).items():
            g.createDimension(k, m)

        def var(k, t, dims, x=None, **attrs):
            y = g.createVariable(k, t, tuple(dims.split()))
            for name, value in attrs.items():
                setattr(y, name, value)
            if x is not None:
                y[:] = x

        def names(k, dim, strings):
            z = np.zeros((len(strings), 33), "S1")
            for i, t in enumerate(strings):
                z[i, : len(t)] = np.frombuffer(t.encode(), "S1")
            var(k, "c", dim + " len_string", z)

        var("time_whole", "d", "time_step", read("time_whole") if restart else None)
        names("coor_names", "num_dim", ["x", "y"])
        for i, c in enumerate("xy"):
            var("coord" + c, "d", "num_nodes", coords[:, i])
        var("node_num_map", "i", "num_nodes", np.arange(1, nn + 1))
        var("elem_num_map", "i", "num_elem", np.arange(1, len(fine) + 1))
        for p, d in [
            ("eb", "num_el_blk"),
            ("ns", "num_node_sets"),
            ("ss", "num_side_sets"),
        ]:
            var(p + "_status", "i", d, read(p + "_status"))
            var(p + "_prop1", "i", d, read(p + "_prop1"), name="ID")
            names(p + "_names", d, [p + str(x) for x in read(p + "_prop1")])
        pos = 0
        for j, c in enumerate(blocks, 1):
            size = len(c) * s * s
            g.createDimension(f"num_el_in_blk{j}", size)
            g.createDimension(f"num_nod_per_el{j}", npe)
            var(
                f"connect{j}",
                "i",
                f"num_el_in_blk{j} num_nod_per_el{j}",
                fine[pos : pos + size] + 1,
                elem_type="QUAD" + str(npe),
            )
            pos += size
        for j, ns in enumerate(node_sets, 1):
            g.createDimension(f"num_nod_ns{j}", len(ns))
            var(f"node_ns{j}", "i", f"num_nod_ns{j}", ns)
        for j, (els, sd) in enumerate(sides, 1):
            g.createDimension(f"num_side_ss{j}", len(els))
            var(f"elem_ss{j}", "i", f"num_side_ss{j}", els)
            var(f"side_ss{j}", "i", f"num_side_ss{j}", sd)
        if restart:
            g.createDimension("num_nod_var", 2)
            names("name_nod_var", "num_nod_var", ["DMX", "DMY"])
            for j, r in enumerate(displ, 1):
                var(f"vals_nod_var{j}", "d", "time_step num_nodes", r[None, :])


if case == "film":
    write(out / "mesh.g", False)
write(out / (file + ".new"), case == "film")
f.close()
(out / (file + ".new")).replace(out / file)
