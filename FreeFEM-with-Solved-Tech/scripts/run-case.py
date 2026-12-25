"""Run a fresh FreeFEM MPI world per backend. Paths are relative to the package root."""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess

CASES = ("plates", "waterhead", "periodic", "insulated", "flux")
root = Path(__file__).resolve().parents[1]
os.chdir(root)
parser = argparse.ArgumentParser()
parser.add_argument("backend", choices=("cpu", "gpu", "both"))
parser.add_argument("names", nargs="+", choices=CASES)
args = parser.parse_args()
ranks = int(os.environ["NP"])
profile = os.getenv("PROFILE", "reference")
if profile not in ("smoke", "reference"):
    parser.error("Use PROFILE=reference or PROFILE=smoke")
out = Path(os.getenv("OUTPUT_DIR", "work/results")).resolve() / profile
backends = ("cpu", "gpu") if args.backend == "both" else (args.backend,)
for lib in ["ffbench"] + (["gpu"] if "gpu" in backends else []):
    if not Path(f"work/build/{lib}.so").is_file():
        parser.error(f"Build {lib}.so with scripts/build-adapter.sh first")
ff = os.getenv("FREEFEM_BIN", str(Path(os.environ["FREEFEM_ROOT"]) / "bin/FreeFem++"))
launch = [os.getenv("MPIEXEC", "mpiexec"), *shlex.split(os.getenv("MPIEXEC_FLAGS", ""))]
for case in args.names:
    example = Path("examples") / case
    params = json.loads((example / "case.json").read_text())
    grid = params["smoke_grid" if profile == "smoke" else "grid"]
    if not 2 <= ranks <= grid:
        parser.error(f"{case}: need 2 <= NP <= {grid}")
    folder = out / case
    folder.mkdir(parents=True, exist_ok=True)
    for backend in backends:
        target = folder / backend
        env = dict(os.environ, CASE_NAME=case, GRID=str(grid), MODE=backend, TARGET=str(target))
        print(f"{profile} {case} grid={grid} backend={backend} ranks={ranks}", flush=True)
        # An interrupted rerun must not pass verification with a stale CSV.
        target.with_suffix(".csv").unlink(missing_ok=True)
        with target.with_suffix(".log").open("w") as log:
            run = subprocess.run(
                [*launch, "-n", str(ranks), ff, "-nw", "-v", "0", str(example / "main.edp")],
                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, env=env,
            )
        if run.returncode or not target.with_suffix(".csv").is_file():
            raise SystemExit(f"Run failed. See {target}.log")
        print(target.with_suffix(".csv").read_text().splitlines()[-1], flush=True)
