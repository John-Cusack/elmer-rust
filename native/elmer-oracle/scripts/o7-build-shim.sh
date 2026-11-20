#!/usr/bin/env bash
# Build the O7 kernel shim against one pristine Elmer arm (report §5.2
# item 8). Oracle-only: the .so links that arm's libelmersolver and is
# loaded by `elmer-oracle o7-replay` and the gated `tests/o7.rs`.
#
# usage: o7-build-shim.sh <build-dir> <out.so>
set -euo pipefail
build=$(cd "$1" && pwd)
out=$2
src=$(dirname "$0")/../o7/o7_shim.f90
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
# The arm's own Fortran flags, so the shim adds no rounding of its own; it
# only copies values in and out of the kernels.
flags=$(sed -n 's/^CMAKE_Fortran_FLAGS_RELEASE:STRING=//p' "$build/CMakeCache.txt")
# The runner's arm library directories (`arm_lib_dirs`). DT_RPATH, not
# RUNPATH: libelmersolver's own dependencies (libmatc, libfhuti) resolve
# through it too, so no LD_LIBRARY_PATH is needed when the shim is loaded.
rpath=$build/fem/src:$build/matc/src:$build/fhutiter/src:$build/mathlibs/src/arpack:$build/mathlibs/src/parpack
gfortran $flags -fPIC -shared -J "$work" -I "$build/fmodules" "$src" \
  -o "$out" -L "$build/fem/src" -lelmersolver -Wl,--disable-new-dtags,-rpath,"$rpath"
echo "built $out against $build ($flags)"
