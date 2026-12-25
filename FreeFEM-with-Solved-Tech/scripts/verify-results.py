#!/usr/bin/env python3
"""Validate each run and compare matching CPU/GPU pairs without a GPU or SDK."""

import argparse
import csv
import json
import math
import os
from pathlib import Path

import numpy as np

from field_checks import probe

ROOT = Path(__file__).resolve().parents[1]
CASES = ("plates", "waterhead", "periodic", "insulated", "flux")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def size(case, n):
    return {
        "plates": (n + 1) ** 2 * (2 * n // 3 + 1),
        "waterhead": (n + 1) * (n // 8 + 1),
        "periodic": (2 * n) ** 3,
        "insulated": (n + 1) ** 2,
        "flux": (n + 1) * (n // 2 + 1),
    }[case]


def read_run(out, case, backend, grid):
    prefix = out / case / backend
    with prefix.with_suffix(".csv").open(newline="") as f:
        (r,) = csv.DictReader(f)
    require(r["case"] == case and r["backend"] == backend, f"Wrong run: {prefix}")
    require(int(r["grid"]) == grid and int(r["rows"]) == size(case, grid), "Wrong mesh size")
    require(int(r["nnz"]) >= int(r["rows"]), "Invalid sparsity count")
    require(2 <= int(r["ranks"]) <= grid, "Invalid MPI size")
    require(int(r["converged"]) > 0 and int(r["fallback"]) == 0, "Convergence or fallback")
    require(0 < int(r["iterations"]) <= 30000, "Iteration count outside solver limits")
    residual = float(r["relative_residual"])
    require(0 <= residual < 1e-8, f"True relative residual: {residual}")
    prep, it, full = (float(r[key + "_s"]) for key in ("preprocessing", "iteration", "full"))
    require(all(math.isfinite(t) and t > 0 for t in (prep, it, full)), "Invalid time")
    require(math.isclose(prep + it, full, rel_tol=1e-12), "Inconsistent combined time")
    fingerprint = prefix.with_suffix(".input").read_text().split()
    require(len(fingerprint) == int(r["ranks"]), "Missing input fingerprints")
    require(all(0 <= int(h, 16) < 2**64 for h in fingerprint), "Invalid fingerprint")
    binary = prefix.with_suffix(".bin")
    require(binary.stat().st_size == int(r["rows"]) * 8, "Wrong solution size")
    field = probe(case, grid, binary)
    print(f"{case}/{backend}  residual={residual:.4e}  full={full:.6f}s  {field}")
    return r, fingerprint, np.memmap(binary, mode="r", dtype="<f8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("backend", choices=["cpu", "gpu", "both"])
    parser.add_argument("cases", nargs="*", metavar="CASE")
    args = parser.parse_args()
    profile = os.getenv("PROFILE", "reference")
    if profile not in ("reference", "smoke"):
        parser.error("Use PROFILE=smoke or PROFILE=reference")
    out = ROOT / os.getenv("OUTPUT_DIR", "work/results") / profile
    for case in args.cases or CASES:
        if case not in CASES:
            parser.error(f"Unknown case {case}")
        params = json.loads((ROOT / "examples" / case / "case.json").read_text())
        grid = params["grid" if profile == "reference" else "smoke_grid"]
        if args.backend != "both":
            read_run(out, case, args.backend, grid)
            continue
        cpu, cf, x = read_run(out, case, "cpu", grid)
        gpu, gf, y = read_run(out, case, "gpu", grid)
        for k in ("grid", "rows", "nnz", "ranks"):
            require(cpu[k] == gpu[k], f"{case}: inconsistent {k}")
        require(cf == gf, f"{case}: matrix or RHS fingerprints differ")
        error = np.linalg.norm(x - y) / np.linalg.norm(x)
        require(0 <= error <= 1e-5, f"{case}: relative solution difference {error}")
        speedup = float(cpu["full_s"]) / float(gpu["full_s"])
        print(f"{case}  relative_difference={error:.4e}  solver_speedup={speedup:.3f}x")


if __name__ == "__main__":
    main()
