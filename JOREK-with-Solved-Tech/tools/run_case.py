#!/usr/bin/env python3
"""Run one JOREK example with PanguLU in a new output directory and check the result."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess

from validate import validate

ROOT = Path(__file__).resolve().parents[1]
CASES = ("pellet", "aug_spi", "rmp", "tear")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--output", type=Path, required=True, help="new run directory")
    parser.add_argument("--binary", help="patched JOREK executable (default: _work/build/jorek_<case>)")
    parser.add_argument("--mpirun", default="mpirun", help="MPI launcher, e.g. 'srun' or 'mpirun -s all'")
    args = parser.parse_args()
    exe = shutil.which(args.binary or str(ROOT / "_work" / "build" / f"jorek_{args.case}"))
    if exe is None:
        parser.error("JOREK executable not found; build it with tools/build-jorek.sh first")
    exe = str(Path(exe).resolve())
    case = ROOT / "cases" / args.case
    meta = json.loads((case / "case.json").read_text())
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    for name, digest in meta["files"].items():
        data = (case / meta["input"] / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"{name} differs from the reference")
        # JOREK restarts from jorek_restart.h5 in the working directory.
        (output / ("jorek_restart.h5" if name == "start.h5" else name)).write_bytes(data)
    env = dict(os.environ)
    env.setdefault("PANGULU_REORDERING_METHOD", meta["solver"]["reordering"])
    env.setdefault("PANGULU_REUSE_LEVEL", meta["solver"]["reuse_level"])
    env.setdefault("OMP_NUM_THREADS", str(meta["solver"]["omp_threads_per_rank"]))
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
    cmd = shlex.split(args.mpirun) + ["-n", str(meta["mpi_ranks"]), exe]
    with (output / "input").open() as stdin, (output / "application.log").open("w") as log:
        rc = subprocess.run(cmd, cwd=output, env=env, stdin=stdin, stdout=log, stderr=subprocess.STDOUT).returncode
    (output / "application-exit.json").write_text(json.dumps({"command": cmd, "returncode": rc}, indent=2) + "\n")
    if rc != 0:
        raise SystemExit(f"JOREK exited with status {rc}; see {output / 'application.log'}")
    result = validate(meta, output)
    (output / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
