#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
"""Copy the text logs of measurement rounds into benchmark/data/ for publication.

Usage: publish_data.py --dest benchmark/data [--scrub NAME]... ROUND_DIR [ROUND_DIR ...]

Copies solver logs, JOREK logs, inputs, validation results and job outputs;
skips HDF5 and matrix files. Home and scratch paths and the given names are
replaced with placeholders. Rounds are renamed round1, round2, ..."""
import argparse
import re
import shutil
from pathlib import Path

KEEP = ("solvers/*.log", "export/*/run.log", "export/*/input",
        "e2e-mumps/*/application.log", "e2e-mumps/*/input", "e2e-mumps/*/exitcode",
        "e2e-pangulu/*/application.log", "e2e-pangulu/*/input", "e2e-pangulu/*/exitcode",
        "e2e-pangulu/*/validation.json", "e2e-pangulu/*/validate.out", "slurm/*.out")


def scrub(text, names):
    text = re.sub(r"/home/[^/\s:]+", "/home/USER", text)
    text = re.sub(r"(/mnt/[^/\s:]+)/[^/\s:]+", r"\1/USER", text)
    for n in names:
        text = re.sub(rf"\b{re.escape(n)}\b", "USER", text)
    return text


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rounds", nargs="+", type=Path)
    ap.add_argument("--dest", type=Path, required=True)
    ap.add_argument("--scrub", action="append", default=[], metavar="NAME")
    a = ap.parse_args()
    for k, src in enumerate(a.rounds, 1):
        dst = a.dest / f"round{k}"
        if dst.exists():
            shutil.rmtree(dst)
        n = 0
        for pat in KEEP:
            for f in sorted(src.glob(pat)):
                out = dst / f.relative_to(src)
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_text(scrub(f.read_text(errors="replace"), a.scrub))
                n += 1
        print(f"{src} -> {dst}: {n} files")


if __name__ == "__main__":
    main()
