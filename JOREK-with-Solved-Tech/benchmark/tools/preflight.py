#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
"""Check a site before any job is submitted. Called by benchmark/run.sh with the
site file already exported into the environment.

Usage: preflight.py [--local] [--rounds N] [--skip-build] [--skip-export]
Exit status 1 if anything required is missing."""
import argparse
import base64
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
ROOT = BENCH.parent
CASES = ("pellet", "aug_spi", "rmp", "tear")
JOREK_REV = "eaf299a66774dc6af66a86c9fad6b369cc43a459"
fails, warns = [], []


def ok(msg):
    print(f"  ok    {msg}")


def bad(msg, hint):
    fails.append(msg)
    print(f"  FAIL  {msg}\n        -> {hint}")


def warn(msg, hint=""):
    warns.append(msg)
    print(f"  warn  {msg}" + (f"\n        -> {hint}" if hint else ""))


def env(name):
    return os.environ.get(name, "")


def need_path(var, sub, what, hint=None):
    base = env(var)
    if not base:
        bad(f"{var} is not set", f"set {var} in the site file ({what})")
        return False
    hits = glob.glob(os.path.join(base, sub)) if sub else ([base] if os.path.exists(base) else [])
    if hits:
        ok(f"{var}: {what}")
        return True
    if var in env("NODE_LOCAL_PATHS").split():
        warn(f"{var}/{sub} not visible on this node", f"{var} is listed in NODE_LOCAL_PATHS; the job checks it on the compute node")
        return True
    bad(f"{var}/{sub} not found ({os.path.join(base, sub)})", hint or f"{var} must point to {what}")
    return False


def license_check(hours_needed):
    lic = env("PANGULU_LICENSE_PATHS")
    if not lic:
        bad("PANGULU_LICENSE_PATHS is not set", "set it in the site file to your PanguLU license file")
        return
    path = lic.split(":")[0]
    if not os.path.isfile(path) or not os.access(path, os.R_OK):
        bad(f"license file not readable: {path}", "check PANGULU_LICENSE_PATHS; licenses are issued by the vendor (https://solved-tech.com/)")
        return
    try:
        words = open(path).read().split()
        info = dict(l.split("=", 1) for l in base64.b64decode(words[1]).decode().splitlines() if "=" in l)
        exp = int(info["not_after"])
    except Exception:
        warn(f"license file {path} found, expiry not readable", "PanguLU itself checks it when the GPU jobs start")
        return
    left = (exp - time.time()) / 3600
    when = time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime(exp))
    serial = info.get("gpu_serial", "?")
    if left <= 0:
        bad(f"PanguLU license expired at {when} (GPU serial {serial})", "renew the license before running; every PanguLU run would fail with status 4")
    elif left < hours_needed:
        bad(f"PanguLU license expires at {when}, in {left:.1f} h; the run needs about {hours_needed:.0f} h plus queueing",
            "renew it first or run fewer rounds (--rounds 1)")
    else:
        ok(f"PanguLU license valid until {when} ({left:.0f} h left), GPU serial {serial}")


def template_check(var):
    path = env(var)
    if not path or not os.path.isfile(path):
        bad(f"{var} not found: {path or '(unset)'}", "point it to a Makefile.inc template that builds unmodified JOREK on that node type")
        return
    names = set(re.findall(r"@([A-Z0-9_]+)@", open(path).read()))
    undefined = sorted(n for n in names if n not in os.environ)
    if undefined:
        bad(f"{var} uses undefined variables: {', '.join(undefined)}", "define them in the site file")
    else:
        ok(f"{var}: {Path(path).name} ({len(names)} placeholders defined)")


def free_gb(path):
    p = Path(path)
    while not p.exists() and p != p.parent:
        p = p.parent
    return shutil.disk_usage(p).free / 2**30, p


def inputs_check():
    good = True
    for c in CASES:
        meta = json.loads((ROOT / "cases" / c / "case.json").read_text())
        for name, digest in meta["files"].items():
            f = ROOT / "cases" / c / meta["input"] / name
            if not f.is_file():
                bad(f"input missing: {f.relative_to(ROOT)}", "check out the repository again")
                good = False
                continue
            head = f.open("rb").read(64)
            if head.startswith(b"version https://git-lfs"):
                bad(f"{f.relative_to(ROOT)} is a Git LFS pointer", "run `git lfs install && git lfs pull`")
                good = False
                continue
            if hashlib.sha256(f.read_bytes()).hexdigest() != digest:
                bad(f"{f.relative_to(ROOT)} differs from case.json", "the input was modified or truncated; restore it with git")
                good = False
    if good:
        ok("inputs of the four examples match case.json (SHA-256)")


def jorek_check():
    git = env("JOREK_GIT")
    if not os.path.isdir(os.path.join(git, ".git")):
        bad(f"JOREK clone not found: {git}", "run.sh clones it; check network access to github.com or clone it yourself")
        return
    r = subprocess.run(["git", "-C", git, "cat-file", "-e", JOREK_REV + "^{commit}"], capture_output=True)
    if r.returncode:
        bad(f"revision {JOREK_REV[:8]} not in {git}", f"git -C {git} fetch origin")
        return
    with tempfile.TemporaryDirectory() as tmp:
        a = subprocess.run(f"git -C '{git}' archive {JOREK_REV} | tar -C '{tmp}' -xf -", shell=True, capture_output=True)
        p = subprocess.run(["git", "apply", "--check", str(ROOT / "patches" / "jorek-pangulu.patch")], cwd=tmp, capture_output=True, text=True)
        e = subprocess.run([sys.executable, str(BENCH / "src" / "patch_export.py"), os.path.join(tmp, "solvers", "mod_mumps.f90")],
                           capture_output=True, text=True)
    if a.returncode or p.returncode:
        bad("patches/jorek-pangulu.patch does not apply to JOREK " + JOREK_REV[:8], (p.stderr or a.stderr.decode()).strip()[:300])
    elif e.returncode:
        bad("src/patch_export.py failed on JOREK " + JOREK_REV[:8], e.stderr.strip()[:300])
    else:
        ok(f"JOREK {JOREK_REV[:8]} present; PanguLU patch and export hook apply")


def slurm_check():
    if not shutil.which("sbatch"):
        bad("sbatch not found", "run on a Slurm login node, or use --local on a node that has both the CPU libraries and the GPU")
        return
    for var in ("SLURM_CPU", "SLURM_GPU", "SLURM_GPU_BUILD"):
        m = re.search(r"--partition[= ](\S+)", env(var))
        if not m:
            warn(f"{var} names no partition; Slurm will use the default one")
            continue
        out = subprocess.run(["sinfo", "-h", "-p", m.group(1), "-o", "%a %D %T"], capture_output=True, text=True).stdout.split("\n")
        rows = [l for l in out if l.strip()]
        if not rows:
            bad(f"{var}: partition {m.group(1)} does not exist", "`sinfo -s` lists the partitions")
        elif all(r.split()[2] in ("down", "drained", "down*", "drain", "drain*") for r in rows if len(r.split()) > 2):
            warn(f"{var}: partition {m.group(1)} has no usable node right now", "jobs will wait in the queue")
        else:
            ok(f"{var}: partition {m.group(1)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--local", action="store_true")
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--skip-build", action="store_true")
    ap.add_argument("--skip-export", action="store_true")
    a = ap.parse_args()
    print("PanguLU and GPU libraries")
    license_check(1.0 + 0.6 * a.rounds)
    need_path("PANGULU_ROOT", "include/pangulu.h", "PanguLU 26.48 headers")
    need_path("PANGULU_ROOT", "lib/libpangulu.so*", "PanguLU 26.48 library")
    if os.path.exists(os.path.join(env("PANGULU_ROOT"), "include/pangulu.h")):
        h = open(os.path.join(env("PANGULU_ROOT"), "include/pangulu.h")).read()
        if "pangulu_get_last_internal_error_code" not in h:
            bad("PANGULU_ROOT is not PanguLU 26.48", "the drivers and adapter need the 26.48 interface")
    need_path("CUDA13", "bin/nvcc", "the CUDA 13 toolkit (PanguLU 26.48)")
    need_path("CUDA13", "lib64/libcudart.so*", "the CUDA 13 runtime")
    need_path("CUDA12", "bin/nvcc", "the CUDA 12 toolkit (cuDSS 1.0.0)")
    need_path("CUDSS", "include/cudss.h", "cuDSS 1.0.0 headers")
    need_path("CUDSS", "lib/libcudss.so*", "cuDSS 1.0.0 library")
    gcc = env("GPU_CC")
    if gcc and (shutil.which(gcc) or os.access(gcc, os.X_OK)):
        ok(f"GPU_CC: {gcc}")
    else:
        bad(f"GPU_CC not found: {gcc or '(unset)'}", "set GPU_CC to a host C++ compiler supported by CUDA 13 (GCC <= 14)")
    print("JOREK dependencies")
    need_path("MPI_HOME", "bin/mpif90", "an MPI installation with Fortran wrappers")
    need_path("MPI_HOME", "bin/mpirun", "an MPI launcher")
    for var, what in (("FFTW_HOME", "FFTW 3"), ("SCALAPACK_HOME", "ScaLAPACK"), ("OPENBLAS_HOME", "OpenBLAS")):
        need_path(var, "lib", what)
    # HDF5 and MUMPS are built from source by jobs 05/06 when missing (benchmark/jobs/deps.sh)
    for label, hdf5, mumps in (("GPU node", env("GPU_HDF5"), env("GPU_MUMPS")),
                               ("CPU node", env("CPU_DEPS") and env("CPU_DEPS") + "/hdf5", env("CPU_DEPS") and env("CPU_DEPS") + "/mumps")):
        if not hdf5 or not mumps:
            bad(f"HDF5/MUMPS location for the {label} is not set", "set GPU_HDF5, GPU_MUMPS and CPU_DEPS in the site file")
        elif glob.glob(hdf5 + "/lib/libhdf5_fortran.*") and os.path.isfile(mumps + "/include/dmumps_c.h"):
            ok(f"HDF5 and MUMPS for the {label}: {hdf5}, {mumps}")
        elif a.skip_build:
            bad(f"HDF5/MUMPS for the {label} missing under {hdf5}, {mumps}", "run without --skip-build so that they are built")
        else:
            warn(f"HDF5/MUMPS for the {label} not found under {hdf5}, {mumps}",
                 "they will be built from source first (about 10 minutes); the sources are downloaded into DEPS_SRC, "
                 "or put hdf5-1.14.6.tar.gz and MUMPS_5.9.1.tar.gz there yourself if the login node is offline")
    need_path("METIS", "lib", "METIS")
    if env("MKL_PIP_VERSION") and not os.path.isfile(os.path.join(env("MKLROOT"), "include/mkl.h")):
        warn(f"oneMKL not found under MKLROOT={env('MKLROOT')}",
             f"oneMKL {env('MKL_PIP_VERSION')} will be installed there from Intel's PyPI wheels (MKL_PIP_VERSION; needs pypi.org)")
    else:
        need_path("MKLROOT", "include/mkl.h", "Intel MKL (PARDISO, ScaLAPACK, BLAS)")
    os.environ.setdefault("MKL_INTERFACE", "gf_lp64")   # same default as jobs/common.sh
    template_check("CPU_MAKEFILE_INC")
    template_check("GPU_MAKEFILE_INC")
    print("Storage")
    for var, need in (("MATS", 7), ("WORK", 2)):
        path = env(var)
        if not path:
            bad(f"{var} is not set", "set it in the site file")
            continue
        gb, where = free_gb(path)
        if not os.access(where, os.W_OK):
            bad(f"{var}: {where} is not writable", f"choose a writable directory for {var}")
        elif gb < need:
            bad(f"{var}: only {gb:.1f} GB free under {where}", f"{var} needs about {need} GB")
        else:
            ok(f"{var}: {path} ({gb:.0f} GB free)")
    if env("LOCAL") and not os.path.isdir(os.path.dirname(env("LOCAL").rstrip("/")) or "/"):
        warn(f"LOCAL parent {os.path.dirname(env('LOCAL'))} does not exist here", "fine if it exists only on compute nodes")
    if a.skip_export:
        csr = {c: os.path.join(env("MATS"), c + ".csr") for c in CASES}
        miss = [c for c, f in csr.items() if not (os.path.isfile(f) and os.path.getsize(f) > 0)]
        if miss:
            bad(f"--skip-export but matrices missing in MATS: {', '.join(miss)}", "drop --skip-export")
        else:
            ok("exported matrices present (--skip-export)")
    if a.skip_build:
        b = Path(env("WORK")) / "bin"
        need = ["coo2csr", "mumps_drv", "pardiso_drv", "pangulu_drv", "cudss_drv"] + [f"jorek_pangulu_{c}" for c in CASES] + \
               [f"jorek_mumps_{v}_{c}" for v in ("upstream", "export") for c in CASES]
        miss = [n for n in need if not (b / n).exists()]
        if miss:
            bad(f"--skip-build but executables missing in {b}: {', '.join(miss[:6])}{' ...' if len(miss) > 6 else ''}", "drop --skip-build")
        else:
            ok(f"executables present in {b} (--skip-build)")
    print("Inputs and JOREK source")
    inputs_check()
    jorek_check()
    if not a.local:
        print("Slurm")
        slurm_check()
    try:
        import matplotlib  # noqa: F401
        ok("matplotlib available for the figures")
    except ImportError:
        warn("matplotlib not installed here", "numbers and check.md are still written; draw the figures anywhere with benchmark/plot.sh")
    print()
    if fails:
        print(f"{len(fails)} problem(s) must be fixed before running; {len(warns)} warning(s).")
        sys.exit(1)
    print(f"All checks passed ({len(warns)} warning(s)).")


if __name__ == "__main__":
    main()
