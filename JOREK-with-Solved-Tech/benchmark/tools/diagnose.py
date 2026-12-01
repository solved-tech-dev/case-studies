#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
"""Scan logs for known errors and print what to do about each one.

Usage: diagnose.py [--since EPOCH] PATH [PATH ...]
PATH may be a file or a directory (searched recursively for text logs).
With --since only files modified after EPOCH are read. Exit status 0 always."""
import argparse
import os
import re
import sys
from pathlib import Path

# (pattern, hint). The first matching line of each pattern is quoted.
RULES = [
    (r"could not download (hdf5|MUMPS)\S* with the expected SHA-256",
     "The HDF5 or MUMPS source release could not be downloaded on this node. Download hdf5-1.14.6.tar.gz "
     "(github.com/HDFGroup/hdf5 releases) and MUMPS_5.9.1.tar.gz (mumps-solver.org) elsewhere and copy them into "
     "DEPS_SRC from the site file; run.sh checks their SHA-256 and starts the build."),
    (r"ERROR: (HDF5|MUMPS) build failed",
     "Building a dependency from source failed; the end of its build log is printed above the error. Check that "
     "MPI_HOME has working mpicc and mpif90 wrappers on the build node, and for MUMPS that SCALAPACK_HOME and "
     "OPENBLAS_HOME (GPU side) or MKLROOT and METIS (CPU side) are correct. Remove the half-built directory and rerun."),
    (r"PanguLU \S+ failed (with )?status 4\b|license_status=[1-9]|license (has )?expired",
     "PanguLU rejected the license (status 4 = license error). Check that PANGULU_LICENSE_PATHS in the site file points "
     "to the license file, that it has not expired, and that it was issued for the GPU serial printed at the top of the "
     "job log. `benchmark/run.sh --check` prints the expiry time. Licenses are renewed by the vendor, see https://solved-tech.com/."),
    (r"PanguLU \S+ failed (with )?status 2\b|PANGULU_STATUS_ALLOC_FAILED",
     "PanguLU could not allocate memory. The examples need a 40 GB GPU used by this job alone."),
    (r"GLIBC_[0-9.]+' not found|GLIBCXX_[0-9.]+' not found|CXXABI_[0-9.]+' not found",
     "A binary or library was built against a newer C/C++ runtime than the node has. Build on the node type that runs "
     "the job (the CPU baseline jobs build on the CPU node), use libraries built for that node (CPU_DEPS), and do not "
     "put a newer gcc-runtime directory into CPU_RUNTIME_LIBS."),
    (r"error while loading shared libraries: (\S+)",
     "A shared library was not found at run time. Add its directory to GPU_RUNTIME_LIBS or CPU_RUNTIME_LIBS in the "
     "site file, then check with `ldd <executable>` on a compute node."),
    (r"CUDA driver version is insufficient|cudaErrorInsufficientDriver|CUDA_ERROR_SYSTEM_DRIVER_MISMATCH|forward compatibility was attempted",
     "The NVIDIA driver is too old for the CUDA runtime. PanguLU 26.48 needs a driver for CUDA 13 (580 or newer); "
     "cuDSS 1.0.0 needs CUDA 12."),
    (r"no CUDA-capable device|cudaErrorNoDevice|CUDA_ERROR_NO_DEVICE|all CUDA-capable devices are busy|NVIDIA-SMI has failed",
     "No usable GPU in this job. Request one through SLURM_GPU (for example --gres=gpu:1), do not set "
     "CUDA_VISIBLE_DEVICES yourself, and make sure no other process holds the GPU in exclusive mode."),
    (r"out of memory|cudaErrorMemoryAllocation|CUDSS_STATUS_ALLOC_FAILED|cuDSS .* failed status 2\b",
     "GPU memory ran out. The reference GPU has 40 GB; run one solver at a time on a GPU nobody else uses."),
    (r"MUMPS job \d error INFOG\(1\)=-(8|9|13|14|15|17|19|20)\b",
     "MUMPS ran out of workspace (INFOG(1)=-8/-9/-13/-14/-15/-17/-19/-20). The benchmark keeps MUMPS defaults on purpose; "
     "to see whether more relaxation helps, rerun the CPU solver job with MUMPS_ICNTL=\"14=50\" exported and report "
     "the override together with the timing."),
    (r"PARDISO phase \d+ error -2\b", "PARDISO ran out of host memory (error -2). The CPU baseline node needs at least 128 GB."),
    (r"PARDISO phase \d+ error -4\b", "PARDISO found a zero pivot (error -4) with its default settings."),
    (r"DUE TO TIME LIMIT|^rc=124$",
     "A job or run hit its time limit. Check the node load; if the node is slow, rerun that round. Jobs that run "
     "several examples accept CASES=\"...\" to split them."),
    (r"oom-kill|OUT_OF_MEMORY|Out Of Memory|Killed\s*$",
     "The job ran out of host memory. Request more memory or a whole node for this job type."),
    (r"unable to lock file|H5Fopen.*lock|file locking",
     "HDF5 file locking failed on this file system. The jobs set HDF5_USE_FILE_LOCKING=FALSE; keep it set if you run JOREK by hand."),
    (r"differs from the reference",
     "An input file does not match cases/<case>/case.json. If the repository uses Git LFS, run `git lfs pull`; "
     "otherwise check out the files again."),
    (r"version https://git-lfs", "This file is a Git LFS pointer. Run `git lfs install && git lfs pull` in the repository."),
    (r"mpirun: (command )?not found|mpirun: No such file|mpif90: (command )?not found",
     "MPI is not where MPI_HOME in the site file points (expected bin/mpif90 and bin/mpirun)."),
    (r"Invalid qos|InvalidQOS|Invalid account|invalid partition|Requested node configuration is not available|Invalid generic resource",
     "Slurm rejected the request. Fix QOS or the SLURM_CPU / SLURM_GPU / SLURM_GPU_BUILD options in the site file; "
     "`sinfo -s` lists partitions and `sacctmgr show assoc user=$USER` lists QOS."),
    (r"patch does not apply|patch failed|does not apply to",
     "The PanguLU patch does not apply. The benchmark needs JOREK revision eaf299a66774dc6af66a86c9fad6b369cc43a459."),
    (r"pangulu\.h: No such file|cannot find -lpangulu|undefined reference to `pangulu_",
     "PanguLU 26.48 was not found or has a different interface. PANGULU_ROOT must contain include/pangulu.h and lib/libpangulu.so of version 26.48."),
    (r"cudss\.h: No such file|cannot find -lcudss",
     "cuDSS was not found. CUDSS must contain include/cudss.h and lib/libcudss.so.1 (cuDSS 1.0.0 for CUDA 12)."),
    (r"dmumps_c\.h: No such file|cannot find -ldmumps|mkl\.h: No such file|cannot find -lmkl",
     "MUMPS or MKL was not found on the CPU node. Check CPU_DEPS (mumps/include, mumps/lib) and MKLROOT."),
    (r"Makefile\.inc.*No such file|is not defined in the site file",
     "The Makefile.inc template or one of its @NAME@ variables is missing; see CPU_MAKEFILE_INC / GPU_MAKEFILE_INC in the site file."),
    (r"NO_EXPORT|CONVERT_FAIL|\.csr is missing",
     "The matrix export did not produce the CSR files. Look at export/<case>/run.log; MATS must be writable from the "
     "CPU node and have about 6 GB free."),
    (r"Segmentation fault|SIGSEGV|signal 11",
     "A process crashed. If it is JOREK, raise the stack limit (`ulimit -s unlimited`) and OMP_STACKSIZE; otherwise "
     "check that the executables were built against the libraries now on LD_LIBRARY_PATH."),
    (r"Fatal error in PMPI|PMI server|bootstrap proxy|HYDRA|hydra_pmi",
     "MPI failed to start. Inside Slurm, Intel MPI may need `mpirun -bootstrap slurm` or I_MPI_PMI_LIBRARY; try the launcher by hand on one node."),
    (r"No space left on device|Disk quota exceeded",
     "A file system is full. LOCAL needs about 10 GB per job; MATS about 6 GB."),
    (r"handle_async_copy", "A copy hung on NFS. The jobs use dd; avoid cp between NFS directories inside jobs."),
]
TEXT_SUFFIXES = {"", ".log", ".out", ".err", ".txt", ".json", ".validate"}
# unpacked source trees of the dependency builds: their configure logs mention MPI and HDF5 options that are not errors
SKIP_DIRS = ("hdf5-1.14.6", "MUMPS_5.9.1")


def files(paths, since):
    for p in paths:
        p = Path(p)
        if p.is_file():
            yield p
        elif p.is_dir():
            for f in sorted(p.rglob("*")):
                if any(d in f.parts for d in SKIP_DIRS):
                    continue
                if f.is_file() and f.suffix in TEXT_SUFFIXES and f.stat().st_size < 50_000_000:
                    if since is None or f.stat().st_mtime >= since:
                        yield f


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="*")
    ap.add_argument("--since", type=float)
    a = ap.parse_args()
    seen = {}
    for f in files(a.paths, a.since):
        try:
            text = f.read_text(errors="replace")
        except OSError:
            continue
        for i, (pat, hint) in enumerate(RULES):
            if i in seen:
                continue
            m = re.search(pat, text, re.M)
            if m:
                line = text[text.rfind("\n", 0, m.start()) + 1:text.find("\n", m.end()) if text.find("\n", m.end()) >= 0 else len(text)]
                seen[i] = (f, line.strip()[:200], hint)
    if not seen:
        print("diagnose: no known error pattern found in the logs; read the job output above for the first error.")
        return
    print("\n================ known problems found ================")
    for f, line, hint in seen.values():
        print(f"* {f}\n    > {line}\n    {hint}\n")


if __name__ == "__main__":
    main()
    sys.exit(0)
