#!/bin/bash
# Benchmarks (strategy report 4.5): Release Fortran Elmer with OpenMP, and
# with MPI, on scaled cases, and the Rust-native Elmer on the same cases;
# median of the runs, with RSS.
#
#   run.sh --arm DIR --out DIR [--scale small|medium|full] [--runs N]
#          [--mode omp|mpi] [--threads T] [--np P] [--cpus LIST] [--cases a,b]
#          [--kind fortran|rust] [--rust DIR --ref DIR --oracle BIN] [--capture]
#
# --arm     a Fortran build, used read-only: the oracle's Release build
#           (oracle-builds.json `release`) for timings. Its ElmerGrid makes
#           the meshes of both kinds, so both solve the same mesh.
# --cpus    the cpus to pin to, e.g. 0-7: OpenMP threads by taskset, MPI
#           ranks one per cpu (mpirun --cpu-list, ordered)
# --kind    fortran (default) times the arm's ElmerSolver(_mpi); rust times
#           <rust>/elmer-run or <rust>/elmer-mpi-run (ELMER_NATIVE=1, no
#           Fortran fallback) and grades every run against the reference
#           tree that reference.sh made for the same scale, mode and worker
#           count (--ref), with `elmer-oracle grade-tree` (--oracle) at its
#           Tier-A bars. A run that is not tier-a-pass stops the script.
# --capture add `Output File` to the case (reference.sh uses it for the
#           untimed Fortran reference runs). Rust runs always write it.
# Writes <out>/runs.tsv (one row per run) and <out>/summary.tsv (medians).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
arm= out= scale=small runs=5 mode=omp threads=8 np=4 cpus= cases=heat3d,elast3d,poisson2d,ns2d,eigen3d
kind=fortran rust= ref= oracle= capture=0
while [ $# -gt 0 ]; do
  case $1 in
    --arm) arm=$2; shift 2 ;; --out) out=$2; shift 2 ;; --scale) scale=$2; shift 2 ;;
    --runs) runs=$2; shift 2 ;; --mode) mode=$2; shift 2 ;; --threads) threads=$2; shift 2 ;;
    --np) np=$2; shift 2 ;; --cpus) cpus=$2; shift 2 ;; --cases) cases=$2; shift 2 ;;
    --kind) kind=$2; shift 2 ;; --rust) rust=$2; shift 2 ;; --ref) ref=$2; shift 2 ;;
    --oracle) oracle=$2; shift 2 ;; --capture) capture=1; shift ;;
    *) echo "unknown argument $1" >&2; exit 2 ;;
  esac
done
[ -n "$arm" ] && [ -n "$out" ] || { echo "--arm and --out are required" >&2; exit 2; }
[ -n "$cpus" ] || cpus=0-$(( (mode == "omp" ? threads : np) - 1 ))
workers=$([ "$mode" = omp ] && echo "$threads" || echo "$np")
case $kind in
  fortran) solver=$arm/fem/src/ElmerSolver; [ "$mode" = omp ] || solver=$arm/fem/src/ElmerSolver_mpi ;;
  rust)
    [ -n "$rust" ] && [ -n "$ref" ] && [ -n "$oracle" ] || { echo "--kind rust needs --rust, --ref and --oracle" >&2; exit 2; }
    # A reference made for another scale, mode or worker count grades nothing.
    [ "$(cat "$ref/meta" 2>/dev/null)" = "$scale $mode $workers" ] \
      || { echo "$ref/meta is not '$scale $mode $workers'" >&2; exit 2; }
    ref=$(cd "$ref" && pwd)
    solver=$rust/elmer-run; [ "$mode" = omp ] || solver=$rust/elmer-mpi-run
    capture=1 ;;
  *) echo "unknown --kind $kind" >&2; exit 2 ;;
esac

# Mesh divisions per case: full sizes from report 4.5, small for smoke tests,
# medium (about 1/8 of the full DOF count) for profiling.
size() {
  case "$scale:$1" in
    full:heat3d) echo 100 ;; full:elast3d) echo 60 ;; full:poisson2d) echo 2000 ;;
    full:ns2d) echo 300 ;; full:eigen3d) echo 30 ;;
    medium:heat3d) echo 50 ;; medium:elast3d) echo 30 ;; medium:poisson2d) echo 700 ;;
    medium:ns2d) echo 100 ;; medium:eigen3d) echo 15 ;;
    small:heat3d) echo 12 ;; small:elast3d) echo 8 ;; small:poisson2d) echo 60 ;;
    small:ns2d) echo 20 ;; small:eigen3d) echo 6 ;;
    *) echo "unknown scale $scale" >&2; exit 2 ;;
  esac
}
grid() { case $1 in poisson2d|ns2d) echo square2d ;; *) echo box3d ;; esac; }
dofs_per_node() { case $1 in elast3d|eigen3d|ns2d) echo 3 ;; *) echo 1 ;; esac; }
# ElmerGrid -partition for MPI: px py pz.
parts() { case $1 in poisson2d|ns2d) echo "2 $(( np / 2 )) 1" ;; *) echo "2 $(( np / 2 )) 1" ;; esac; }

# hwloc's GL component probes the X server and hangs without one.
export HWLOC_COMPONENTS=-gl
export ELMER_HOME=$arm/fem/src ELMER_LIB=$arm/fem/src/modules
export LD_LIBRARY_PATH=$arm/fem/src:$arm/matc/src:$arm/fhutiter/src:$arm/mathlibs/src/arpack:$arm/mathlibs/src/parpack${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
if [ "$mode" = omp ]; then
  export OMP_NUM_THREADS=$threads OMP_PROC_BIND=true OMP_PLACES=cores
else
  # One thread per rank, left where mpirun bound it: OMP_PROC_BIND=true
  # would pin every unbound rank to the first core of its mask.
  export OMP_NUM_THREADS=1 OMP_PROC_BIND=false
  unset OMP_PLACES
fi
# The Rust arm: the native engine only, never the Fortran fallback.
[ "$kind" = rust ] && { export ELMER_NATIVE=1; unset ELMER_FORTRAN_SOLVER; }
mkdir -p "$out"
[ -f "$out/runs.tsv" ] || printf 'case\tkind\tmode\tscale\tworkers\trun\tdofs\twall_s\telmer_real_s\tmax_rss_kb\ttier_a\n' > "$out/runs.tsv"

# The binary result file the grader reads, added to the Simulation section.
add_output() {
  awk '{ print } tolower($1) == "simulation" && NF == 1 { print "  Output File = \"case.result\""; print "  Binary Output = Logical True" }' "$1" > "$1.new"
  mv "$1.new" "$1"
}

for c in ${cases//,/ }; do
  n=$(size "$c"); w="$out/$scale-$mode-$c"
  rm -rf "$w"; mkdir -p "$w"; cp "$here/cases/$c/case.sif" "$w/"
  [ "$capture" = 1 ] && add_output "$w/case.sif"
  sed "s/@N@/$n/g" "$here/cases/$(grid "$c").grd.in" > "$w/mesh.grd"
  (cd "$w" && "$arm/elmergrid/src/ElmerGrid" 1 2 mesh.grd > grid.log 2>&1)
  nodes=$(awk 'NR==1{print $1}' "$w/mesh/mesh.header")
  dofs=$(( nodes * $(dofs_per_node "$c") ))
  if [ "$mode" = mpi ]; then
    (cd "$w" && "$arm/elmergrid/src/ElmerGrid" 2 2 mesh -partition $(parts "$c") > part.log 2>&1)
  fi
  for r in $(seq 1 "$runs"); do
    rm -f "$w"/time.*
    # No result file may survive from the previous run to be graded again.
    find "$w" -name 'case.result*' -delete
    if [ "$mode" = omp ]; then
      (cd "$w" && taskset -c "$cpus" /usr/bin/time -v -o time.0 "$solver" case.sif > run-$r.log 2>&1) && st=0 || st=$?
      rss=$(awk -F': ' '/Maximum resident set size/{print $2}' "$w/time.0")
      wall=$(awk -F': ' '/Elapsed \(wall clock\)/{print $2}' "$w/time.0")
    else
      t0=$(date +%s.%N)
      (cd "$w" && mpirun --cpu-list "$cpus" --bind-to cpu-list:ordered -np "$np" \
        sh -c '/usr/bin/time -v -o time.$OMPI_COMM_WORLD_RANK "$0" case.sif' "$solver" > run-$r.log 2>&1) && st=0 || st=$?
      t1=$(date +%s.%N)
      # Ranks' RSS summed; wall from the launcher.
      rss=$(cat "$w"/time.* | awk -F': ' '/Maximum resident set size/{s+=$2} END{print s}')
      wall=$(echo "$t1 - $t0" | bc -l)
    fi
    wall=$(echo "$wall" | awk -F: '{ if (NF==3) print $1*3600+$2*60+$3; else if (NF==2) print $1*60+$2; else print $1 }')
    real=$(awk '/SOLVER TOTAL TIME\(CPU,REAL\)/{print $NF}' "$w/run-$r.log" | tail -1)
    # Fortran prints its trailer; the Rust engine prints none, so its finish
    # check is the exit status (and the grade below), and it has no
    # SOLVER TOTAL TIME of its own.
    if [ "$kind" = fortran ]; then
      grep -q "ELMER SOLVER FINISHED" "$w/run-$r.log" || { echo "$c run $r did not finish; see $w/run-$r.log" >&2; exit 1; }
    else
      [ "$st" = 0 ] || { echo "$c run $r exited $st; see $w/run-$r.log" >&2; exit 1; }
    fi
    tier=-
    if [ "$kind" = rust ]; then
      # A fast wrong answer does not count: grade this run's fields against
      # the Fortran reference at its Tier-A bars before recording it.
      rm -rf "$w/grade"; mkdir -p "$w/grade/$c"; ln -s "$w" "$w/grade/$c/run"
      "$oracle" grade-tree "$here/cases" "$ref" "$w/grade" "$ref/tolerances.json" > "$w/grade-$r.tsv" 2> "$w/grade-$r.err" || true
      tier=$(awk -F'\t' -v c="$c" '$1 == c { print $2 }' "$w/grade-$r.tsv")
      if [ "${c#eigen}" != "$c" ]; then
        # An eigenvector's sign, and its rotation among equal eigenvalues,
        # are free: eigen.py grades eigen cases (see there).
        g=$ref/$c/run
        rels=$(cd "$g" && find . -name 'case.result*' ! -name '*.pos' | sed 's|^\./||' | sort -V | paste -sd,)
        : > "$w/grade-$r.fields"
        for f in ${rels//,/ }; do
          "$oracle" grade-fields "$g/$f" "$w/$f" --tolerances "$ref/tolerances.json" --test "$c" --file "$f" >> "$w/grade-$r.fields" || true
        done
        armargs=()
        for a in "$ref"/arms/*/"$c"/run; do armargs+=(--arm "$a:$a/run-1.log"); done
        "$here/eigen.py" --files "$rels" --ref "$g" --ref-log "$g/run-1.log" --cand "$w" --cand-log "$w/run-$r.log" \
          --grade "$w/grade-$r.fields" "${armargs[@]}" > "$w/eigen-$r.txt" 2>&1 || true
        tier=$(tail -1 "$w/eigen-$r.txt")
      fi
      [ "$tier" = tier-a-pass ] || [ "$tier" = eigen-pass ] || { echo "$c run $r graded '${tier:-nothing}'; see $w/grade-$r.tsv" >&2; exit 1; }
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$c" "$kind" "$mode" "$scale" "$workers" "$r" "$dofs" "$wall" "$real" "$rss" "$tier" >> "$out/runs.tsv"
  done
done

# Medians per case, mode, scale and worker count.
python3 - "$out/runs.tsv" "$out/summary.tsv" <<'PY'
import csv, statistics, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
groups = {}
for r in rows:
    groups.setdefault((r["case"], r.get("kind", "fortran"), r["mode"], r["scale"], r["workers"], r["dofs"]), []).append(r)
with open(sys.argv[2], "w") as f:
    f.write("case\tkind\tmode\tscale\tworkers\tdofs\truns\tmedian_wall_s\tmedian_elmer_real_s\tmedian_max_rss_kb\n")
    for k, rs in sorted(groups.items()):
        def med(key, fmt):
            xs = [float(r[key]) for r in rs if r.get(key)]
            return format(statistics.median(xs), fmt) if xs else "-"
        f.write("\t".join(k) + f"\t{len(rs)}\t{med('wall_s', '.3f')}\t{med('elmer_real_s', '.3f')}\t{med('max_rss_kb', '.0f')}\n")
PY
column -t -s $'\t' "$out/summary.tsv"
