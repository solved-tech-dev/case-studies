# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
"""Read a JOREK HDF5 restart file and evaluate fields on the bicubic Hermite elements."""
import numpy as np, h5py
def basis(ns):
    u = np.linspace(0, 1, ns); S, T = np.meshgrid(u, u, indexing="ij"); S = S.ravel(); T = T.ravel()
    F0 = lambda a: 1 - 3*a**2 + 2*a**3; dF0 = lambda a: -6*a + 6*a**2
    G0 = lambda a: 3*a*(1-a)**2;        dG0 = lambda a: 3*(1-a)*(1-3*a)
    F1 = lambda a: 3*a**2 - 2*a**3;     dF1 = lambda a: 6*a - 6*a**2
    G1 = lambda a: 3*a**2*(1-a);        dG1 = lambda a: 3*a*(2-3*a)
    B = np.zeros((3, 4, 4, S.size))
    for k in range(4):
        fs, gs, dfs, dgs = (F0, G0, dF0, dG0) if k in (0, 3) else (F1, G1, dF1, dG1)
        ft, gt, dft, dgt = (F0, G0, dF0, dG0) if k in (0, 1) else (F1, G1, dF1, dG1)
        B[0, k] = [fs(S)*ft(T), gs(S)*ft(T), fs(S)*gt(T), gs(S)*gt(T)]
        B[1, k] = [dfs(S)*ft(T), dgs(S)*ft(T), dfs(S)*gt(T), dgs(S)*gt(T)]
        B[2, k] = [fs(S)*dft(T), gs(S)*dft(T), fs(S)*dgt(T), gs(S)*dgt(T)]
    return B
class Case:
    def __init__(s, path, ns=6):
        f = h5py.File(path, "r")
        s.x = f["x"][()]; s.v = f["values"][()]; size = f["size"][()]; vert = f["vertex"][()]
        s.ne = int(f["n_elements"][0]); s.nn = int(f["n_nodes"][0]); s.nper = int(f["n_period"][0])
        s.B = basis(ns); s.nodes = vert[:, :s.ne] - 1; s.sz = size[:, :, :s.ne]
        s.R = s.interp(s.x[0, :, 0, :]); s.Z = s.interp(s.x[1, :, 0, :])
        idx = np.arange(ns*ns).reshape(ns, ns)
        a, b, c, d = idx[:-1, :-1].ravel(), idx[1:, :-1].ravel(), idx[1:, 1:].ravel(), idx[:-1, 1:].ravel()
        loc = np.vstack([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
        s.tris = (loc[None] + (np.arange(s.ne)*ns*ns)[:, None, None]).reshape(-1, 3)
    def interp(s, arr):   # arr (4 deg, n_nodes) -> (3, ne, np)
        a = arr[:, s.nodes] * s.sz
        return np.einsum("jke,dkjp->dep", a, s.B)
    def field(s, iv, harm=(0,), phi=0.0):
        """harm: 0 = n0, 1 = cos, 2 = sin component (n = n_period)"""
        out = 0
        for h in harm:
            w = 1.0 if h == 0 else (np.cos(s.nper*phi) if h == 1 else np.sin(s.nper*phi))
            out = out + w * s.interp(s.v[iv, :, h, :])
        return out
    def grad(s, F):   # dF/dR, dF/dZ from the s,t derivatives
        R, Z = s.R, s.Z; J = R[1]*Z[2] - R[2]*Z[1]
        return (F[1]*Z[2] - F[2]*Z[1]) / J, (-F[1]*R[2] + F[2]*R[1]) / J
