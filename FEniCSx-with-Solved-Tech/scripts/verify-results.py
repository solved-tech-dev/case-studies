#!/usr/bin/env python3
"""Check convergence, matrix probes and final fields, then compare paired runs."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CASES = ("cube", "box", "periodic", "nonlinear")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_case(root, name, mode, config):
    folder = root / name / mode
    record = json.loads((folder / "run.json").read_text())
    cells = config["cells"]
    rows = record["rows"]
    check(
        record["case"] == name
        and record["mode"] == mode
        and record["dims"] == cells
        and record["ranks"] > 0,
        f"{folder}: inconsistent case or backend",
    )
    count = math.prod(n + 1 for n in cells)
    periodic = name == "periodic"
    order = 2 * cells[0] * (cells[1] + 1) if periodic else count
    field = np.load(folder / "field.npy", allow_pickle=False)
    check(
        field.dtype == np.float64
        and field.shape == (count, 2 if periodic else 1)
        and np.isfinite(field).all(),
        f"{folder}: invalid field",
    )
    if periodic:
        stride = cells[1] + 1
        check(
            np.array_equal(field[:stride], field[-stride:]),
            f"{folder}: periodic constraint violated",
        )
    if "newton" in config:
        newton = config["newton"]
        check(
            0 < len(rows) <= newton["max_iterations"],
            f"{folder}: invalid Newton step count",
        )
        if "newton_residual" in record:
            initial = record["newton_initial"]
            threshold = max(
                newton["absolute_tolerance"], initial * newton["relative_tolerance"]
            )
            check(
                math.isfinite(initial) and 0 <= record["newton_residual"] <= threshold,
                f"{folder}: Newton residual too large",
            )
    else:
        check(len(rows) == 1, f"{folder}: expected one system")
    for i, row in enumerate(rows, 1):
        where = f"{folder}, system {i}"
        check(
            row["n"] == order
            and row["nnz"] >= order
            and row["method"] == config["method"],
            f"{where}: wrong system or method",
        )
        check(
            row["tol"] == config["relative_tolerance"]
            and row["limit"] == config["max_iterations"],
            f"{where}: solver parameters differ",
        )
        check(
            row["converged"] == 1
            and 0 <= row["it"] <= row["limit"]
            and 0 <= row["rel"] <= row["tol"],
            f"{where}: convergence or true residual check failed",
        )
        timing = ["analysis", "setup", "solve"]
        if mode == "gpu":
            check(
                row["calls"] == row["it"] and row["fallback"] == 0,
                f"{where}: GPU callbacks or fallback",
            )
            timing += ["gather", "plugin", "wall"]
            check(
                row["wall"] >= row["gather"] + row["plugin"]
                and row["plugin"] >= sum(row[k] for k in timing[:3]),
                f"{where}: incompatible GPU timers",
            )
        else:
            check(row["reason"] > 0, f"{where}: PETSc solve failed")
        check(all(0 <= row[k] < math.inf for k in timing), f"{where}: invalid timing")
    prep = sum(r["analysis"] + r["setup"] for r in rows)
    iteration = sum(r["solve"] for r in rows)
    full = prep + iteration
    check(full > 0, f"{folder}: nonpositive Full")
    print(
        f"{name} {mode}: {len(rows)} systems, {sum(r['it'] for r in rows)} iterations, max residual {max(r['rel'] for r in rows):.3e}, Preprocessing {prep:.6f} s, Iteration {iteration:.6f} s, Full {full:.6f} s"
    )
    return record, field, full


def probe(row):
    return np.asarray([row["anorm"], row["rhs"], *row["probe"]], dtype=float)


def compare(root, name):
    cfg = json.loads((ROOT / "examples" / name / "case.json").read_text())
    cpu, u, tc = read_case(root, name, "cpu", cfg)
    gpu, v, tg = read_case(root, name, "gpu", cfg)
    check(
        cpu["ranks"] == gpu["ranks"] and len(cpu["rows"]) == len(gpu["rows"]),
        f"{name}: inconsistent ranks or system counts",
    )
    lhs, rhs = cpu["rows"][0], gpu["rows"][0]
    check(lhs["nnz"] == rhs["nnz"], f"{name}: nonzero counts differ")
    a, b = probe(lhs), probe(rhs)
    check(
        a.shape == b.shape == (5,)
        and np.max(np.abs(a - b) / np.maximum(1.0, np.abs(a))) <= 1e-8,
        f"{name}: initial systems differ",
    )
    error = np.linalg.norm(u - v) / (np.linalg.norm(u) or 1.0)
    check(error <= 1e-4, f"{name}: relative field difference {error} exceeds 1e-4")
    wall = sum(r["wall"] for r in gpu["rows"])
    print(
        f"{name} PASS: field difference {error:.3e}, Full {tc / tg:.2f}x, GPU adapter {wall:.6f} s, including transfers {tc / wall:.2f}x"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "work/results")
    parser.add_argument("--case", choices=CASES)
    args = parser.parse_args()
    for name in [args.case] if args.case else CASES:
        compare(args.output, name)
