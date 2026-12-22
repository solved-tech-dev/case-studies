"""Independently check the saved Newton correction using the original CSR."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix


def check(case, solution):
    path = case / "system.bin"
    with path.open("rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
        if h.hexdigest() != (case / "input.sha256").read_text().split()[0]:
            raise ValueError("The assembled system changed.")
        f.seek(0)
        n, nz, width = map(int, np.fromfile(f, "<i8", 3))
        if (
            width != 8
            or not (0 < n <= nz < 2**31)
            or path.stat().st_size != 32 + 16 * n + 12 * nz
        ):
            raise ValueError("Unexpected CSR dimensions.")
        ptr = np.fromfile(f, "<i8", n + 1)
        col = np.fromfile(f, "<i4", nz)
        values = np.fromfile(f, "<f8", nz)
        b = np.fromfile(f, "<f8", n)
    A = csr_matrix((values, col, ptr), shape=(n, n))
    A.check_format(full_check=True)
    if (
        not A.has_canonical_format
        or not np.isfinite(values).all()
        or not np.isfinite(b).all()
    ):
        raise ValueError("Non-canonical or non-finite input")
    if solution.stat().st_size != n * 8:
        raise ValueError("Wrong solution size")
    x = np.fromfile(solution, "<f8")
    norm = np.linalg.norm(b)
    if norm == 0:
        raise ValueError("Zero right-hand side")
    rel = float(np.linalg.norm(A @ x - b) / norm)
    if not 0 <= rel <= 1e-8:
        raise ValueError(f"Invalid solution, residual {rel}")
    print(
        json.dumps(
            dict(
                n=n,
                stored=nz,
                nonzero=int(np.count_nonzero(values)),
                relative_residual=rel,
            )
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("case", type=Path)
    p.add_argument("solution", type=Path)
    args = p.parse_args()
    check(args.case, args.solution)
