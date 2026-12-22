"""Stage the exact GUTS inputs and refine them in an empty working directory."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
REV = "f16bca7bec3791dc838db5858e19b282ac2a0358"


def stage(key, dest, original):
    meta = json.loads((HERE / key / "model.json").read_text())
    dest.mkdir(parents=True, exist_ok=False)
    source = Path(os.environ.get("GUTS_PROBLEMS", HERE.parent / "vendor" / "problems"))
    for name, expected in meta["files"].items():
        path = source / meta["problem"] / name
        if path.is_file():
            content = path.read_bytes()
        else:
            url = f"https://raw.githubusercontent.com/goma/guts/{REV}/problems/{meta['problem']}/{name}"
            with urllib.request.urlopen(url, timeout=90) as r:
                content = r.read()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(f"checksum mismatch: {name}")
        (dest / name).write_bytes(content)
    inp = dest / meta["input"]
    raw, count = re.subn(
        r"^Solution Algorithm[ \t]*=.*$",
        "Solution Algorithm = umf",
        inp.read_text(),
        flags=re.M,
    )
    if count != 1:
        raise ValueError("expected one solver card")
    raw = re.sub(
        r"^(Amesos Solver Package|MUMPS ICNTL 14)[ \t]*=.*\n", "", raw, flags=re.M
    )
    inp.write_text(raw)
    if not original:
        subprocess.run(
            [
                sys.executable,
                str(HERE / "refine.py"),
                str(dest),
                str(meta["subdivisions"]),
            ],
            check=True,
        )
    (dest / "model.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=("roll", "plating", "film"))
    parser.add_argument("run", type=Path)
    parser.add_argument("--original", action="store_true")
    args = parser.parse_args()
    stage(args.case, args.run.resolve() / args.case, args.original)
