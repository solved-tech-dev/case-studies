#!/usr/bin/env python3
"""Check a JOREK run directory against cases/<case>/case.json."""
import argparse
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def parse(log_text):
    steps, calls, blocks = [], {"full": 0, "refactor": 0}, set()
    config = None
    for line in log_text.splitlines():
        if re.search(r"\*\s+time step :", line):
            steps.append(None)
        elif (m := re.search(r"Number of iterations:\s*(\d+)", line)) and steps and steps[-1] is None:
            steps[-1] = int(m.group(1))
        elif m := re.search(r"PANGULU bridge: full factor n=(\d+) nnz=(\d+)", line):
            calls["full"] += 1
            blocks.add((int(m.group(1)), int(m.group(2))))
        elif re.search(r"PANGULU bridge: refactor n=\d+", line):
            calls["refactor"] += 1
        elif m := re.search(r"PANGULU bridge: config reordering=(L\d) reuse=(L\d)", line):
            config = m.groups()
    return steps, calls, blocks, config


def validate(meta, run_dir, iteration_tolerance=1):
    run_dir = Path(run_dir)
    steps, calls, blocks, config = parse((run_dir / "application.log").read_text(errors="replace"))
    ref = meta["gmres_iterations"]
    if len(steps) != meta["steps"] or None in steps:
        raise ValueError(f"expected {meta['steps']} completed steps, found GMRES counts {steps}")
    if any(abs(a - b) > iteration_tolerance for a, b in zip(steps, ref)):
        raise ValueError(f"GMRES iterations {steps} differ from reference {ref} by more than {iteration_tolerance}")
    expected_blocks = {(b["n"], b["nnz"]) for b in meta["blocks"]}
    if blocks != expected_blocks:
        raise ValueError(f"preconditioner blocks {sorted(blocks)} differ from {sorted(expected_blocks)}")
    if calls != meta["pangulu_calls"]:
        raise ValueError(f"PanguLU calls {calls} differ from {meta['pangulu_calls']}")
    return {"case": meta["case"], "steps": len(steps), "gmres_iterations": steps,
            "reference_iterations": ref, "pangulu_calls": calls, "config": config, "status": "ok"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("run_dir", type=Path)
    args = parser.parse_args()
    meta = json.loads((ROOT / "cases" / args.case / "case.json").read_text())
    print(json.dumps(validate(meta, args.run_dir), indent=2))


if __name__ == "__main__":
    main()
