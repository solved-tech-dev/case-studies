#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
"""Summarize one or more measurement rounds and compare them with the article.

Usage: collect.py ROUND_DIR [ROUND_DIR ...] --output DIR [--tol 0.10]

Writes DIR/numbers.json (median of the rounds for every value, the raw values
of each round, and how many rounds contributed) and DIR/check.md.

Timing:
  standalone: the BEST line of each driver (each phase is the best of its
    repetitions); first = analysis + factorization + one solve,
    refactorization = refactorization with the same pattern + one solve.
  in JOREK: per time step, the maximum 'Elapsed time analysis' over the ranks
    plus the maximum 'Elapsed time factorize', i.e. the factorization of the
    largest block on the critical path."""
import argparse
import json
import re
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = ["pellet", "aug_spi", "rmp", "tear"]
STEPS = {"pellet": 5, "aug_spi": 5, "rmp": 3, "tear": 5}   # compared steps (rmp step 4 diverges with both solvers)
LOGS = {"MUMPS": "{c}-mumps.log", "PARDISO": "{c}-pardiso.log", "cuDSS": "{c}-cudss.log",
        "PanguLU": "{c}-pangulu.log", "PanguLU+IR3": "{c}-pangulu-ir3.log"}
NUM = r"([-+0-9.Ee]+)"


def best(path):
    if not path.exists():
        return None
    text = path.read_text(errors="replace")
    m = re.search(r"^BEST analysis %s factor %s solve %s refactor %s resolve %s \| first %s refac\+solve %s" % ((NUM,) * 7), text, re.M)
    if not m:
        return None
    v = [float(x) for x in m.groups()]
    res = [float(x) for x in re.findall(r"relres\s*=?\s*" + NUM, text)]
    mat = re.search(r"n=(\d+) nnz=(\d+)", text)
    return {"analysis": v[0], "factor": v[1], "solve": v[2], "refactor": v[3], "resolve": v[4], "first": v[5],
            "refac_solve": v[6], "relres_last": res[-1] if res else None,
            "n": int(mat.group(1)) if mat else None, "nnz": int(mat.group(2)) if mat else None}


def settings(path):
    """The solver settings line a driver printed, for the record."""
    if not path.exists():
        return None
    for ln in path.read_text(errors="replace").splitlines():
        if re.match(r"\s*(defaults after JOB=-1|iparm \(one-based\))", ln) or ln.startswith("matrix "):
            yield ln.strip()


def steps(path):
    """Per time step: GMRES iterations and the factorization time JOREK reports."""
    if not path.exists():
        return None
    out, cur = [], None
    for ln in path.read_text(errors="replace").splitlines():
        if re.search(r"\*\s+time step :", ln):
            cur = {"an": [], "fa": [], "its": None}
            out.append(cur)
            continue
        if cur is None:
            continue
        m = re.match(r"\s*\d+\s*#+\s*Elapsed time (analysis|factorize)\s*:\s*" + NUM, ln)
        if m:
            cur["an" if m.group(1) == "analysis" else "fa"].append(float(m.group(2)))
            continue
        m = re.search(r"Number of iterations:\s*(\d+)", ln)
        if m and cur["its"] is None:
            cur["its"] = int(m.group(1))
    res = []
    for s in out:
        if s["its"] is None:      # unfinished step
            continue
        fac = (max(s["an"], default=0.0) + max(s["fa"])) if s["fa"] else None
        res.append({"gmres": s["its"], "factor": fac})
    return res or None


def collect_round(d):
    r = {"standalone": {}, "in_jorek": {}, "settings": {}}
    for c in CASES:
        r["standalone"][c] = {k: best(d / "solvers" / v.format(c=c)) for k, v in LOGS.items()}
        r["in_jorek"][c] = {"MUMPS": steps(d / "e2e-mumps" / c / "application.log"),
                            "PanguLU": steps(d / "e2e-pangulu" / c / "application.log")}
        for k, v in LOGS.items():
            s = settings(d / "solvers" / v.format(c=c))
            if s is not None:
                r["settings"].setdefault(k, list(s))
    return r


def med(vals):
    vals = [v for v in vals if v is not None]
    return statistics.median(vals) if vals else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rounds", nargs="+", type=Path)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--tol", type=float, default=0.10)
    a = ap.parse_args()
    rounds = [d for d in a.rounds if d.is_dir()]
    missing_dirs = [str(d) for d in a.rounds if not d.is_dir()]
    if missing_dirs:
        print("warning: not a directory, skipped: " + ", ".join(missing_dirs), file=sys.stderr)
    if not rounds:
        sys.exit("no round directories found")
    ref = json.loads((HERE / "reference.json").read_text())
    per_round = {d.name: collect_round(d) for d in rounds}
    R = list(per_round.values())
    nums = {"standalone": {}, "in_jorek": {}, "n_rounds": {}, "settings": R[0]["settings"]}
    missing = []
    for c in CASES:
        nums["standalone"][c] = {}
        for k in LOGS:
            got = [r["standalone"][c][k] for r in R if r["standalone"][c][k]]
            nums["standalone"][c][k] = {f: (med([g[f] for g in got]) if f not in ("n", "nnz") else got[0][f])
                                        for f in got[0]} if got else None
            nums["n_rounds"][f"{c} {k}"] = len(got)
            if not got:
                missing.append(f"solvers/{LOGS[k].format(c=c)}")
        nums["in_jorek"][c] = {}
        for k, sub in (("MUMPS", "e2e-mumps"), ("PanguLU", "e2e-pangulu")):
            got = [r["in_jorek"][c][k] for r in R if r["in_jorek"][c][k]]
            nums["n_rounds"][f"{c} JOREK {k}"] = len(got)
            if not got:
                nums["in_jorek"][c][k] = None
                missing.append(f"{sub}/{c}/application.log")
                continue
            ns = min(len(g) for g in got)
            its = [[g[i]["gmres"] for g in got] for i in range(ns)]
            nums["in_jorek"][c][k] = [{"gmres": its[i][0], "gmres_all_rounds_equal": len(set(its[i])) == 1,
                                       "factor": med([g[i]["factor"] for g in got])} for i in range(ns)]
    nums["rounds"] = per_round
    a.output.mkdir(parents=True, exist_ok=True)
    (a.output / "numbers.json").write_text(json.dumps(nums, indent=2, ensure_ascii=False) + "\n")

    rows, flagged = [], [0]

    def row(name, refv, got):
        if got is None:
            rows.append(f"| {name} | {fmt(refv)} | missing | — |")
            flagged[0] += 1
            return
        if isinstance(refv, list):
            dev = max(abs(g - r) / r for g, r in zip(got, refv))
        else:
            dev = abs(got - refv) / refv if refv else 0.0
        flag = "" if dev <= a.tol else " ⚠"
        flagged[0] += dev > a.tol
        rows.append(f"| {name} | {fmt(refv)} | {fmt(got)} | {dev * 100:.1f}%{flag} |")

    for c in CASES:
        s = nums["standalone"][c]
        m = ref["matrices"][c]
        got = s["PanguLU"] or s["MUMPS"] or s["cuDSS"]
        row(f"{c} matrix order", m["n"], got and got["n"])
        row(f"{c} nonzeros", m["nnz"], got and got["nnz"])
        for solver, (f_ref, r_ref) in ref["standalone"][c].items():
            b = s[solver]
            row(f"{c} {solver} first", f_ref, b and b["first"])
            row(f"{c} {solver} refactor+solve", r_ref, b and b["refac_solve"])

    def jorek_factor(c, step, solver):
        st = nums["in_jorek"][c][solver]
        return st[step - 1]["factor"] if st and len(st) >= step else None

    for key, refv in ref["in_jorek"].items():
        c, step = key.split()
        for solver in ("MUMPS", "PanguLU"):
            row(f"in JOREK {c} step {step} {solver}", refv[solver], jorek_factor(c, int(step), solver))

    def ratio(c, num, den, k):
        x, y = nums["standalone"][c][num], nums["standalone"][c][den]
        return x[k] / y[k] if x and y else None

    calc = {}
    for name, (num, den, k) in ref["range_defs"].items():
        # tearing mode reaches 1e-8 in one solve, so the article uses unrefined PanguLU there
        vals = [ratio(c, num, "PanguLU" if (den == "PanguLU+IR3" and c == "tear") else den, k) for c in CASES]
        calc[name] = [min(vals), max(vals)] if None not in vals else None
    first, refac = [], []
    for key in ref["in_jorek"]:
        c, step = key.split()
        x, y = jorek_factor(c, int(step), "MUMPS"), jorek_factor(c, int(step), "PanguLU")
        (first if step == "1" else refac).append(x / y if x and y else None)
    calc["in JOREK first: MUMPS / PanguLU"] = [min(first), max(first)] if None not in first else None
    calc["in JOREK refactorization: MUMPS / PanguLU"] = [min(refac), max(refac)] if None not in refac else None
    for name, refv in ref["ranges"].items():
        row(name, refv, calc.get(name))
    nums["ratios"] = calc

    same = total = 0
    for c in CASES:
        x, y = nums["in_jorek"][c]["MUMPS"], nums["in_jorek"][c]["PanguLU"]
        if x and y:
            for p, q in list(zip(x, y))[:STEPS[c]]:
                total += 1
                same += p["gmres"] == q["gmres"]
    nums["gmres_same_steps"] = [same, total]
    rows.append(f"| steps with the same GMRES iterations as MUMPS | {ref['gmres_same_steps'][0]} / {ref['gmres_same_steps'][1]} | {same} / {total} | "
                f"{'same' if [same, total] == ref['gmres_same_steps'] else 'different'} |")
    (a.output / "numbers.json").write_text(json.dumps(nums, indent=2, ensure_ascii=False) + "\n")

    sett = "\n".join(f"- {k}: `{' | '.join(v)}`" for k, v in nums["settings"].items())
    head = (f"# Benchmark summary\n\n"
            f"Rounds: {len(rounds)} ({', '.join(d.name for d in rounds)}). Every value is the median of the rounds that "
            f"produced it (`n_rounds` in numbers.json). Ratios are recomputed from these medians.\n\n"
            f"The **article** column holds the numbers published in the PanguLU 26.48 JOREK article (default-baseline "
            f"edition). That article was produced by this benchmark: unmodified JOREK and every library with its defaults "
            f"(see docs/BENCHMARK.md), median of three rounds, so every value should agree within machine variation. ⚠ marks a relative difference "
            f"above {a.tol * 100:.0f}%.\n\nSolver settings recorded in the logs:\n\n{sett}\n\n"
            f"| Item | Article | This run | Difference |\n|---|---|---|---|\n")
    tail = f"\n\nItems above the threshold or missing: {flagged[0]}\n"
    if missing:
        tail += "\nMissing results (no usable log in any round):\n\n" + "\n".join(f"- {x}" for x in missing) + \
                "\n\nRun `benchmark/run.sh --diagnose` to scan the logs for known errors.\n"
    (a.output / "check.md").write_text(head + "\n".join(rows) + tail)
    print(f"wrote {a.output / 'numbers.json'} and {a.output / 'check.md'}")
    if missing:
        print(f"{len(missing)} results missing; see {a.output / 'check.md'}", file=sys.stderr)


def fmt(v):
    if isinstance(v, list):
        return f"{v[0]:.2f}–{v[1]:.2f}"
    if isinstance(v, float):
        return f"{v:.3f}"
    return str(v)


if __name__ == "__main__":
    main()
