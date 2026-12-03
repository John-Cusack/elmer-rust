# Benchmarks: Fortran baselines and the Rust arm (strategy report 4.5)

These are the reference timings of the Fortran Elmer that later speed claims
are compared against, and the Rust-native Elmer timed on the same cases
(see "The Rust arm" below). Report 4.5 sets the rules:
- Release Fortran with OpenMP, and Release with MPI, on the same pinned BLAS;
- 4–6 scaled cases;
- the median of at least 5 runs on a quiesced, pinned host, with RSS.

## Cases

Every mesh is a structured unit box or square built by the arm's `ElmerGrid`
from `cases/*.grd.in`.

| Case | Solver | Full mesh | DOF (full) | Linear solver |
|---|---|---|---:|---|
| `heat3d` | HeatSolve, steady, unit source, one side at 0 | 100³ hexahedra | 1,030,301 | CG + ILU0 |
| `elast3d` | StressSolve, self-weight, one side clamped | 60³ hexahedra | 680,943 | BiCGStab(4) + ILU0 |
| `poisson2d` | HeatSolve 2-D, boundary at 0 | 2000² quads | 4,004,001 | CG + ILU0 |
| `ns2d` | FlowSolve lid cavity, Re 100, Newton after 3 | 300² quads | 271,803 | BiCGStab(4) + ILU1 |
| `eigen3d` | StressSolve, 10 lowest modes (ARPACK) | 30³ hexahedra | 89,373 | BiCGStab(4) + ILU0 |

`--scale small` runs the same cases on small meshes as a smoke test (each
under a second). `--scale medium` (heat3d 50³, elast3d 30³, poisson2d 700²,
ns2d 100², eigen3d 15³; about 1/8 of the full DOF count) is for profiling.

## Running

The arm is the oracle's `release` build in `../oracle-builds.json`:
- Release, OpenMP and Open MPI 4.1.6, reference netlib BLAS/LAPACK;
- used read-only;
- no Fortran is built here.

```
A=/home/john/firstmate/data/elmer-s0-oracle/build-release
bench/run.sh --arm $A --out OUT --scale full --runs 5 --mode omp --threads 8 --cpus 0-7
bench/run.sh --arm $A --out OUT --scale full --runs 5 --mode mpi --np 8 --cpus 0-7
```

**Pinning:**
- **OpenMP:** `taskset -c CPUS`, with `OMP_PROC_BIND=true` and `OMP_PLACES=cores`.
- **MPI:** `mpirun --cpu-list CPUS --bind-to cpu-list:ordered`, rank k on the k-th cpu of the list, with `OMP_NUM_THREADS=1` and `OMP_PROC_BIND=false`, on an `ElmerGrid -partition 2 np/2 1` mesh.
  - Open MPI reads the list as core numbers (0-15 on the super server) and binds each rank to that core's first hardware thread, which is the cpu of the same number. Keep `--cpus` within 0-15, so both modes use the same cpus; 16-31 are refused in MPI mode.
  - Checked with `taskset -cp` on a 4-rank run on `--cpus 8-11`: the ranks were on cpus 8, 9, 10 and 11.
  - Until 2026-12-03 this was `mpirun --cpu-set CPUS --bind-to core`, which binds no rank: `--report-bindings` prints "not bound".
  - Each rank then had one OpenMP thread under `OMP_PROC_BIND=true` and `OMP_PLACES=cores`, and libgomp pinned it to the first core of its mask. Every rank ran on one core.
- `HWLOC_COMPONENTS=-gl` is set, because hwloc's GL probe hangs without an X server.

**Output:**

| File | Columns |
|---|---|
| `OUT/runs.tsv` (one row per run) | case, kind (`fortran` or `rust`), mode, scale, workers, run, DOF, wall time, ElmerSolver's own `SOLVER TOTAL TIME` (real), max RSS, the Rust run's grade |
| `OUT/summary.tsv` | the median of each |

The 2026-11-21 files predate the `kind` and grade columns.

**Wall time and RSS:**
- **OpenMP:** wall time is `/usr/bin/time -v`'s.
- **MPI:** wall time is the launcher's, and RSS is the sum over the ranks.
- **Check:** a run that does not reach `ELMER SOLVER FINISHED` stops the script.

## The Rust arm

`run.sh --kind rust` times `elmer-run` (OpenMP mode) or `elmer-mpi-run`
under `mpirun` (MPI mode) from `--rust DIR`. It runs with `ELMER_NATIVE=1`
and without `ELMER_FORTRAN_SOLVER`, so no case can fall back to Fortran.
Everything else is the Fortran arm's:
- the same `case.sif`;
- the same mesh, made by the Fortran arm's `ElmerGrid`;
- the same pinning, `OMP_NUM_THREADS` and MPI partitioning;
- the same output columns.

Two differences:
- **Output file.** Every Rust run also writes `Output File`, so that it can
  be graded. The timed Fortran runs do not, so the Rust times include the
  write.
- **Trailer.** The Rust engine prints no `ELMER SOLVER FINISHED` or
  `SOLVER TOTAL TIME` lines, so its finish check is the exit status, and
  its solver-time column is empty.

**A fast wrong answer does not count.** Every Rust run is graded before
its row is written, and a run that does not pass stops the script.

`reference.sh` makes the reference for one scale, mode and worker count:
- **Runs:** the Release, FMA and OpenBLAS arms each run every case once
  (`run.sh --capture`, untimed).
- **Bars:** `elmer-oracle sigma-table` turns the arms' distances from
  Release into per-field Tier-A bars, the way the oracle's
  `tolerances.json` was made: 10·σ_F, or 1e-10 where the arms agree
  bitwise.
- **Serial arm.** In OpenMP mode with more than one thread, the Release
  build on one thread is a third sensitivity arm. The thread count
  reorders Fortran's threaded sums, a reordering report 4.5 permits. The
  Rust kernels follow the serial Fortran order, so σ_F has to include it.
  - At medium scale, the 8-thread and the 1-thread Release runs of eigen3d
    find different 10th modes (7671.165 and 7611.540), and Rust matches the
    1-thread run bit for bit.
  - On every other case Fortran's bars hardly move.

`run.sh` grades each run's result files against the Release run with
`elmer-oracle grade-tree`, and needs `tier-a-pass`.

**Eigen cases** are graded by `eigen.py` instead:
- **Why.** An eigenvector's sign is arbitrary. Among equal eigenvalues
  (the box's square cross-section gives pairs) so is its rotation. An arm
  that finds one mode more or less also shifts every later index. Fortran's
  own arms differ in all three ways, so per-mode σ_F reaches O(1) there.
- **Eigenvalues:** each must equal Release's to printed precision.
- **Modes outside a pair:** each field must pass its Tier-A bar.
- **Every cluster of equal eigenvalues, single modes included:** the
  candidate's modes must lie in Release's span. The bar is 10× the
  sensitivity arms' own distance, with the arms' modes matched by
  eigenvalue, not by index.
- **Not graded:** a mode where some arm finds a different eigenvalue has no
  bar, as in `sigma-table`. It is listed in the run's `eigen-N.txt`.

```
A=/home/john/firstmate/data/elmer-s0-oracle
O=<elmer-oracle built from this repo>/release/elmer-oracle
R=<native target dir>/release
bench/reference.sh --arms $A --oracle $O --out REF --scale medium --mode omp --threads 8 --cpus 0-7
bench/run.sh --kind rust --rust $R --ref REF --oracle $O --arm $A/build-release \
  --out OUT --scale medium --runs 5 --mode omp --threads 8 --cpus 0-7
```

At main `62ad75e` the Rust engine runs on one thread; the OpenMP mode's
thread count reaches only the Fortran arm.

## State

- **Smoke test** (`--scale small`, one run, 2 threads or 2 ranks): passes for all five cases in both modes on the super server.
  - Heat, elasticity and Poisson converge.
  - The cavity's Newton iteration converges in 7 nonlinear iterations.
  - ARPACK returns the 10 modes.
- **Full baselines:** taken 2026-11-21 (01:01Z to 03:55Z), see below.

## Results: S0 baseline, 2026-11-21

**The MPI half of this baseline is invalid.** All 8 ranks ran on one core
(see Pinning above), so its MPI columns measure one core, not 8 ranks. It
will be re-taken with the fixed pinning in the quiet window, together with
the Rust arm. The OpenMP half is unaffected.

Raw data: `results/2026-11-21/{omp,mpi}/{runs,summary}.tsv`.

- **Host:** the super server, 16 cores / 32 threads, 62 GB RAM.
- **Arm:** the oracle's Release+OpenMP build, used read-only, from branch commit `3932b36`.
- **Settings:** full scale, 5 runs per case; the tables show medians.
- **Pinning:** both modes ran on cpus 0-7. OpenMP used 8 threads (`OMP_PROC_BIND=true`, `OMP_PLACES=cores`); MPI used 8 ranks (`--bind-to core`) on an 8-part mesh.
- **Order:** the OpenMP set ran first, then the MPI set.
- **Load:** 1-minute load average 4-6 at the start and 14.06 at the end (5- and 15-minute averages 11.59 and 11.18). Other users' jobs were running, so some timings, mostly the later MPI ones, may be inflated. These are a first baseline, not a quiesced measurement.

| Case | DOF | OpenMP wall (s) | OpenMP max RSS (MB) | MPI wall (s), invalid | MPI RSS, summed over ranks (MB) |
|---|---:|---:|---:|---:|---:|
| heat3d | 1,030,301 | 14.6 | 1,293 | 30.3 | 2,166 |
| elast3d | 680,943 | 64.3 | 1,289 | 99.0 | 2,617 |
| poisson2d | 4,004,001 | 129.1 | 3,126 | 272.4 | 4,711 |
| ns2d | 271,803 | 53.1 | 334 | 252.6 | 746 |
| eigen3d | 89,373 | 168.6 | 292 | 1003.2 | 780 |

Elmer's own reported real time agrees with wall time to within 0.3 s in every row.

At 8 workers, MPI looked slower than OpenMP on every case, 1.5x to 6.0x. The cause was the pinning: all 8 ranks shared one core. The MPI wall column (labelled "invalid" above) is not a measurement of 8 ranks.
