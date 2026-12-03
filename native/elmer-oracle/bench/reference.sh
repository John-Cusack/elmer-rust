#!/bin/bash
# The Fortran reference a Rust bench run is graded against (strategy report
# 4.5: a fast wrong answer does not count), with Tier-A bars made the way
# the oracle makes them (report 4.2, src/tolerance.rs): σ_F is the largest
# relative-Linf distance between the golden Release arm and the FMA and
# OpenBLAS sensitivity arms on the same case, and each field's bar is
# max(10·σ_F, 1e-10 where the arms agree bitwise).
#
# One arm more in OpenMP mode with more than one thread: the same Release
# build on one thread (`serial`). The thread count reorders Fortran's
# threaded sums, a legitimate reordering (report 4.5 frees threaded
# assembly and SpMV), and the Rust kernels follow the serial Fortran order,
# so σ_F must see it: at medium scale the 8-thread and 1-thread Release runs
# of eigen3d find different modes, and Rust matches the 1-thread run bit
# for bit.
#
#   reference.sh --arms DIR --oracle BIN --out DIR [--scale small|medium|full]
#                [--mode omp|mpi] [--threads T] [--np P] [--cpus LIST] [--cases a,b]
#
# --arms    the directory holding the oracle's build-release, build-fma and
#           build-openblas arms, used read-only
# --oracle  an `elmer-oracle` binary built from this repo
# Each arm runs every case once through run.sh --capture at the given
# scale, mode and worker count (untimed). Writes, under <out>:
#   registry.tsv, <case>/run      the Release run (the reference), in the
#                                 layout `elmer-oracle grade-tree` reads
#   arms/{fma,openblas[,serial]}/<case>/run
#   tolerances.json               `elmer-oracle sigma-table` over the arms
#   sigma.tsv                     its per-case worst σ_F
#   meta                          "<scale> <mode> <workers>", checked by run.sh
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
arms= oracle= out= scale=small mode=omp threads=8 np=4 cpus= cases=heat3d,elast3d,poisson2d,ns2d,eigen3d
while [ $# -gt 0 ]; do
  case $1 in
    --arms) arms=$2; shift 2 ;; --oracle) oracle=$2; shift 2 ;; --out) out=$2; shift 2 ;;
    --scale) scale=$2; shift 2 ;; --mode) mode=$2; shift 2 ;; --threads) threads=$2; shift 2 ;;
    --np) np=$2; shift 2 ;; --cpus) cpus=$2; shift 2 ;; --cases) cases=$2; shift 2 ;;
    *) echo "unknown argument $1" >&2; exit 2 ;;
  esac
done
[ -n "$arms" ] && [ -n "$oracle" ] && [ -n "$out" ] || { echo "--arms, --oracle and --out are required" >&2; exit 2; }
workers=$([ "$mode" = omp ] && echo "$threads" || echo "$np")
mkdir -p "$out"; out=$(cd "$out" && pwd)
pass=(--scale "$scale" --mode "$mode" --threads "$threads" --np "$np" --cases "$cases" --runs 1 --capture)
[ -n "$cpus" ] && pass+=(--cpus "$cpus")
for a in release fma openblas; do
  "$here/run.sh" --arm "$arms/build-$a" --out "$out/raw/$a" "${pass[@]}" > "$out/raw-$a.log"
done
sens=(fma openblas)
if [ "$mode" = omp ] && [ "$threads" -gt 1 ]; then
  first=$( [ -n "$cpus" ] && echo "${cpus%%[-,]*}" || echo 0 )
  "$here/run.sh" --arm "$arms/build-release" --out "$out/raw/serial" "${pass[@]}" --threads 1 --cpus "$first" > "$out/raw-serial.log"
  sens+=(serial)
fi
: > "$out/registry.tsv"
for c in ${cases//,/ }; do
  printf '%s\t%s\t%s\n' "$c" "$c" "$([ "$mode" = omp ] && echo 1 || echo "$np")" >> "$out/registry.tsv"
  rm -rf "$out/$c"; mkdir -p "$out/$c"
  ln -s "../raw/release/$scale-$mode-$c" "$out/$c/run"
  for a in "${sens[@]}"; do
    rm -rf "$out/arms/$a/$c"; mkdir -p "$out/arms/$a/$c"
    ln -s "../../../raw/$a/$scale-$mode-$c" "$out/arms/$a/$c/run"
  done
done
"$oracle" sigma-table "$here/cases" "$out/tolerances.json" "$out" \
  $(for a in "${sens[@]}"; do echo "$a=$out/arms/$a"; done) > "$out/sigma.tsv"
echo "$scale $mode $workers" > "$out/meta"
column -t -s $'\t' "$out/sigma.tsv"
