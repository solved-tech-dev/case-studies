"""Independent checks in the original coordinates. No new solves are performed."""

from pathlib import Path

import numpy as np


def probe(case, grid, filename):
    x = np.memmap(Path(filename), mode="r", dtype="<f8")
    if not np.isfinite(x).all() or not np.linalg.norm(x) > 0:
        raise ValueError("Nonfinite or empty field")
    r = {"stored_min": float(x.min()), "stored_max": float(x.max())}

    def check(value, condition):
        if not condition:
            raise ValueError((case, value, r))

    def fixed(*edges):
        r["homogeneous_boundary_error"] = max(float(np.abs(e).max()) for e in edges)
        check("prescribed boundary", r["homogeneous_boundary_error"] <= 1e-10)

    def norm_error(a, target, limit):
        r["relative_nodal_error"] = float(
            np.linalg.norm(a - target) / np.linalg.norm(target)
        )
        check("reference field", r["relative_nodal_error"] < limit)

    n = grid
    if case == "plates":
        nz = 2 * n // 3
        a = x.reshape(n + 1, n + 1, nz + 1)
        w = slice(3 * n // 10, 7 * n // 10 + 1)
        k0, k1, k2, k3 = [round(s * nz) for s in (0.34, 0.4, 0.6, 0.66)]
        lower = a[w, w, k0 : k1 + 1]
        upper = a[w, w, k2 : k3 + 1]
        fixed(
            lower[[0, -1]],
            lower[:, [0, -1]],
            lower[:, :, [0, -1]],
            upper[[0, -1]],
            upper[:, [0, -1]],
            upper[:, :, [0, -1]],
        )
        r["electrode_error_V"] = float(max(abs(upper).max(), abs(lower).max()))
        r["center_potential_V"] = float(a[n // 2, n // 2, nz // 2])
        check("electrodes", r["electrode_error_V"] < 1e-6)
        check("potential", abs(r["center_potential_V"] - 1) < 0.02)
    elif case == "waterhead":
        a = x.reshape(n + 1, n // 8 + 1)
        fixed(a[-1, :], a[:, -1])
        r["interior_head_center"] = float(a[n // 2, n // 16])
        check("interior head", 0 < r["interior_head_center"] < 2.1)
    elif case == "periodic":
        q = 2 * n
        a = x.reshape(q, q, q)
        fixed(a[0, q // 4, 0:1])
        t = np.arange(q) * (2 * np.pi / q)
        exact = (
            np.sin(t + 2 * np.pi / 3)[:, None, None]
            * np.sin(t + np.pi / 2)[None, :, None]
            * np.sin(t + 4 * np.pi / 3)[None, None, :]
        )
        norm_error(a, exact, 2e-3)
    elif case == "insulated":
        a = x.reshape(n + 1, n + 1)
        fixed(a[:, 0])
        y = np.linspace(0, 1, n + 1)
        norm_error(a, np.broadcast_to(y - 0.5 * y * y, a.shape), 1e-4)
    elif case == "flux":
        a = x.reshape(n + 1, n // 2 + 1)
        fixed(a[0], a[:, -1])
        exact = (
            np.linspace(0, 50, n + 1)[:, None] + np.linspace(0, 5, n // 2 + 1)[None, :]
        )
        norm_error(a[1:, :-1], exact[1:, :-1], 1e-5)
    else:
        raise KeyError(case)
    return r
