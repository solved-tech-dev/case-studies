# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
# HDF5 and MUMPS for JOREK, built from the official source releases, and
# optionally Intel oneMKL from Intel's PyPI wheels (MKL_PIP_VERSION).
# Sourced by run.sh (have_* checks, fetch_sources on the login node) and by
# the jobs 05-build-deps-cpu and 06-build-deps-gpu (build_hdf5, build_mumps).

HDF5_TGZ=hdf5-1.14.6.tar.gz
HDF5_SHA256=e4defbac30f50d64e1556374aa49e574417c9e72c6b1de7a4ff88c4b1bea6e9b
HDF5_URLS="https://github.com/HDFGroup/hdf5/releases/download/hdf5_1.14.6/$HDF5_TGZ"
MUMPS_TGZ=MUMPS_5.9.1.tar.gz
MUMPS_SHA256=659c9b57646b5a003ac618baa1faf9dd2044e46c732b3daaccbc7158003e1b46
MUMPS_URLS="https://mumps-solver.org/$MUMPS_TGZ https://coin-or-tools.github.io/ThirdParty-Mumps/$MUMPS_TGZ"

have_mkl()   { [[ -f $1/include/mkl.h ]] && compgen -G "$1/lib/libmkl_core.so*" > /dev/null; }
have_hdf5()  { compgen -G "$1/lib/libhdf5_fortran.*" > /dev/null && [[ -d $1/include ]]; }
have_mumps() { [[ -f $1/include/dmumps_c.h ]] && compgen -G "$1/lib/libdmumps.*" > /dev/null; }

# fetch_sources: download the tarballs into DEPS_SRC (once) and check their SHA-256
fetch_sources() {
  local name sha urls f u
  mkdir -p "$DEPS_SRC" || { echo "cannot create DEPS_SRC=$DEPS_SRC"; return 1; }
  for name in HDF5 MUMPS; do
    f=$DEPS_SRC/$(eval echo "\$${name}_TGZ"); sha=$(eval echo "\$${name}_SHA256"); urls=$(eval echo "\$${name}_URLS")
    if [[ -f $f ]] && echo "$sha  $f" | sha256sum -c --status; then continue; fi
    for u in $urls; do
      echo "downloading $u"
      curl -fsSL --connect-timeout 20 -m 600 -o "$f.part" "$u" && echo "$sha  $f.part" | sha256sum -c --status && { mv "$f.part" "$f"; break; }
      rm -f "$f.part"
    done
    [[ -f $f ]] || { echo "ERROR: could not download $(basename "$f") with the expected SHA-256 from: $urls"
                     echo "Download it elsewhere and put it into DEPS_SRC=$DEPS_SRC."; return 1; }
  done
}

# build_hdf5 PREFIX: parallel HDF5 with the Fortran and high-level interfaces (mpicc/mpif90 from PATH)
build_hdf5() {
  local prefix=$1 log=$W/hdf5.log
  rm -rf "$prefix"; mkdir -p "$prefix"
  tar -C "$W" -xzf "$DEPS_SRC/$HDF5_TGZ" || return 1
  (cd "$W/hdf5-1.14.6" &&
   ./configure --prefix="$prefix" --enable-parallel --enable-fortran --enable-hl --disable-tests --disable-tools \
       CC=mpicc FC=mpif90 CFLAGS=-O2 FCFLAGS=-O2 &&
   make -j"$NJ" && make install) > "$log" 2>&1 || { tail -40 "$log"; echo "ERROR: HDF5 build failed (log above)"; return 1; }
  echo "BUILT HDF5 in $prefix"
}

# build_mumps PREFIX SCALAPACK_LIBS BLAS_LIBS ORDERINGS_DEFS ORDERINGS_LIBS ORDERINGS_INC OPT
# double precision, MPI + OpenMP, static libraries
build_mumps() {
  local prefix=$1 scalap=$2 blas=$3 odefs=$4 olibs=$5 oinc=$6 opt=$7 log=$W/mumps.log f
  rm -rf "$prefix"; mkdir -p "$prefix/lib" "$prefix/include"
  # AR and OUTC/OUTF end with a space ($(NOTHING) keeps it): MUMPS writes $(AR)$@ and $(OUTC)$@
  tar -C "$W" -xzf "$DEPS_SRC/$MUMPS_TGZ" || return 1
  cat > "$W/MUMPS_5.9.1/Makefile.inc" << EOF
PLAT    =
LIBEXT  = .a
OUTC    = -o \$(NOTHING)
OUTF    = -o \$(NOTHING)
RM      = /bin/rm -f
CC      = mpicc
FC      = mpif90
FL      = mpif90
AR      = ar vr \$(NOTHING)
RANLIB  = ranlib
LPORDDIR = \$(topdir)/PORD/lib/
IPORD    = -I\$(topdir)/PORD/include/
LPORD    = -L\$(LPORDDIR) -lpord
ORDERINGSF  = -Dpord $odefs
ORDERINGSC  = \$(ORDERINGSF)
LORDERINGS  = $olibs \$(LPORD)
IORDERINGSF =
IORDERINGSC = $oinc \$(IPORD)
LIBPAR  = $scalap
LIBBLAS = $blas
LIBOTHERS = -lpthread
CDEFS   = -DAdd_
OPTF    = $opt -fopenmp -fallow-argument-mismatch
OPTL    = $opt -fopenmp
OPTC    = $opt -fopenmp
INCS    =
LIBS    = \$(LIBPAR)
LIBSEQNEEDED =
EOF
  (cd "$W/MUMPS_5.9.1" && make -j"$NJ" d) > "$log" 2>&1 || { tail -40 "$log"; echo "ERROR: MUMPS build failed (log above)"; return 1; }
  for f in "$W"/MUMPS_5.9.1/lib/*.a "$W"/MUMPS_5.9.1/PORD/lib/*.a; do copy_file "$f" "$prefix/lib/$(basename "$f")"; done
  for f in "$W"/MUMPS_5.9.1/include/*.h; do copy_file "$f" "$prefix/include/$(basename "$f")"; done
  echo "BUILT MUMPS in $prefix"
}

# install_mkl VERSION PREFIX: Intel oneMKL from the official PyPI wheels (mkl, mkl-include, mkl-devel),
# unpacked into PREFIX/lib and PREFIX/include with the unversioned links needed for linking.
# These wheels carry the mkl_intel_lp64 interface layer only; set MKL_INTERFACE=intel_lp64 (see site.env.example).
install_mkl() {
  local ver=$1 prefix=$2 dir=$DEPS_SRC/mkl-$1
  mkdir -p "$dir" || return 1
  python3 - "$ver" "$dir" "$prefix" << 'EOF' || { echo "ERROR: could not install oneMKL $ver from PyPI into $prefix"; return 1; }
import hashlib, json, os, sys, urllib.request, zipfile
ver, wheels, prefix = sys.argv[1:]
for pkg in ("mkl", "mkl-include", "mkl-devel"):
    meta = json.load(urllib.request.urlopen(f"https://pypi.org/pypi/{pkg}/{ver}/json", timeout=60))
    f = next(u for u in meta["urls"] if u["filename"].endswith(".whl") and "manylinux" in u["filename"] and "x86_64" in u["filename"])
    path = os.path.join(wheels, f["filename"])
    if not (os.path.exists(path) and hashlib.sha256(open(path, "rb").read()).hexdigest() == f["digests"]["sha256"]):
        print("downloading", f["url"])
        data = urllib.request.urlopen(f["url"], timeout=600).read()
        if hashlib.sha256(data).hexdigest() != f["digests"]["sha256"]:
            sys.exit(f"SHA-256 mismatch for {f['filename']}")
        open(path, "wb").write(data)
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            key = ".data/data/"
            if key not in name or name.endswith("/"):
                continue
            out = os.path.join(prefix, name.split(key, 1)[1])
            os.makedirs(os.path.dirname(out), exist_ok=True)
            with z.open(name) as src, open(out, "wb") as dst:
                dst.write(src.read())
lib = os.path.join(prefix, "lib")
for f in os.listdir(lib):
    if ".so." in f:
        link = os.path.join(lib, f.split(".so.")[0] + ".so")
        if not os.path.exists(link):
            os.symlink(f, link)
print(f"installed oneMKL {ver} in {prefix}")
EOF
}
