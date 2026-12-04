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
- **Full baselines:** taken 2026-11-21 (01:01Z to 03:55Z), and with the Rust
  arm and fixed MPI pinning on 2026-12-04 (02:05 to 04:55 EST), see below.

## Results: Rust vs Fortran, 2026-12-04

Raw data: `results/2026-12-04/<arm>/{runs,summary}.tsv`, `progress.log`, and
the host monitor's per-case summary in `monitor.md`.

- **Host:** the super server (Ryzen 9 5950X, 16 cores / 32 threads, 62 GB RAM).
- **Window:** a quiet window granted for this run; the other Elmer lane
  started no server runs during it.
- **Fortran arm:** the oracle's Release+OpenMP build, used read-only (as in 2026-11-21).
- **Rust arms:**
  - **serial kernels:** main `ca1c41e`. The engine runs on one thread;
    `--threads 8` reaches only the Fortran arm.
  - **threaded:** `ca1c41e` plus the unmerged branch that runs SpMV and the
    ILU triangular solves on a rayon pool of `OMP_NUM_THREADS` workers
    (commit `da21e41`; bitwise the serial result at 1 to 16 threads).
  - **MPI:** the serial-kernels binary, one rank per cpu.
- **Settings:** full scale on cpus 0-7. OpenMP used 8 threads, MPI 8 ranks on
  an 8-part mesh with the fixed pinning (one rank per cpu). Five runs per case,
  except the serial-kernels arm, which has three. The tables show medians.
- **Grading:** every Rust run passed Tier A against the Fortran reference of
  its mode (`tier-a-pass`; eigen3d `eigen-pass`).
- **Gate:** the run started once every cpu in 0-7 and 16-23 was under 15% busy
  for three consecutive minutes (load 2.06). The host's idle floor is 11-12%
  busy per cpu, so the first gate, at 10%, never opened.
- **Load:** other processes used at most 1.6% of the 8 benchmark cpus' time
  during any case, and under 1% in all but two (mostly `beam.smp`; see
  `monitor.md`). Run-to-run spread is under 1% for every arm except the
  threaded one, under 3%. No case was re-run.

Median wall time (s):

| Case | DOF | Fortran OpenMP 8 | Rust serial kernels | Rust threaded 8 | Fortran MPI 8 | Rust MPI 8 |
|---|---:|---:|---:|---:|---:|---:|
| heat3d | 1,030,301 | 14.27 | 16.40 | 19.13 | 13.17 | 13.12 |
| elast3d | 680,943 | 63.18 | 52.05 | 41.06 | 41.12 | 38.62 |
| poisson2d | 4,004,001 | 126.41 | 149.49 | 185.23 | 158.54 | 163.89 |
| ns2d | 271,803 | 51.82 | 51.18 | 125.72 | 48.49 | 46.76 |
| eigen3d | 89,373 | 165.83 | 147.65 | 260.30 | 102.49 | 104.31 |

Fortran time over Rust time (above 1, Rust is faster):

| Case | OpenMP 8 vs Rust serial kernels | OpenMP 8 vs Rust threaded 8 | MPI 8 vs Rust MPI 8 |
|---|---:|---:|---:|
| heat3d | 0.87 | 0.75 | 1.00 |
| elast3d | 1.21 | 1.54 | 1.06 |
| poisson2d | 0.85 | 0.68 | 0.97 |
| ns2d | 1.01 | 0.41 | 1.04 |
| eigen3d | 1.12 | 0.64 | 0.98 |

Median max RSS (MB; MPI summed over ranks):

| Case | Fortran OpenMP 8 | Rust serial kernels | Fortran MPI 8 | Rust MPI 8 |
|---|---:|---:|---:|---:|
| heat3d | 1,293 | 992 | 2,165 | 2,945 |
| elast3d | 1,289 | 1,413 | 2,617 | 4,587 |
| poisson2d | 3,127 | 1,874 | 4,713 | 5,098 |
| ns2d | 334 | 286 | 747 | 892 |
| eigen3d | 292 | 373 | 782 | 1,016 |

- **MPI:** at 8 ranks Rust and Fortran run within 6% of each other on every case.
- **One Rust thread vs 8 Fortran threads:**
  - elast3d and eigen3d are 21% and 12% faster in Rust;
  - ns2d is even;
  - heat3d and poisson2d are 13% and 15% slower.
- **Instruction counts:** on the small meshes single-thread Rust executes
  0.42x to 0.71x single-thread Fortran's instructions in every case
  (callgrind).
- **Threaded Rust:** the threaded branch is faster than the serial kernels
  only on elast3d (0.79x). It is slower on the other four, by up to 2.46x on
  ns2d. It is therefore not merged.
- **MPI baseline:** this table replaces the invalid MPI half of the
  2026-11-21 baseline. With one rank per cpu, Fortran MPI takes 0.62x
  (eigen3d) to 1.25x (poisson2d) of Fortran OpenMP's time. The mis-pinned
  runs took 1.5x to 6.0x.
- **Fortran OpenMP vs 2026-11-21:** the five medians are 1.6% to 2.4% lower today.

What the OpenMP comparison measures:

- **Cores used:** Fortran's OpenMP build reports its own CPU and real time
  (`SOLVER TOTAL TIME`). Its 8 threads keep 2.2 to 4.9 cores busy. The Rust
  serial-kernels arm uses one.

  | Case | Fortran OpenMP 8 CPU (s) | Real (s) | Cores busy |
  |---|---:|---:|---:|
  | heat3d | 55.8 | 14.3 | 3.9 |
  | elast3d | 142.1 | 63.2 | 2.2 |
  | poisson2d | 619.6 | 126.4 | 4.9 |
  | ns2d | 207.9 | 51.8 | 4.0 |
  | eigen3d | 680.3 | 165.8 | 4.1 |

- **Iteration counts:** Rust reproduces serial Fortran's arithmetic, so its
  Krylov iteration counts are serial Fortran's. Fortran's OpenMP build sums
  its dot products in another order, and on poisson2d its CG converges in
  957 iterations instead of 1078. Per iteration, Rust on one thread takes
  0.139 s and Fortran on 8 threads 0.132 s.
  - **heat3d:** 142 iterations in every arm.
  - **MPI:** Rust and Fortran match each other (heat3d 183, poisson2d 1452).

Measured afterwards on the same day, loaded host, cores 8-15, interleaved
pairs, results byte-identical:

- **Threaded SpMV alone** (branch `fm/elmer-lane-perf-spmv-par`, 8 threads,
  bitwise the serial product):
  - heat3d 16.82 s to 16.33 s (n=5) and poisson2d 158.3 s to 153.1 s (n=3);
  - 2.6x to 2.8x the CPU time.

  It is not proposed.
- **LU factors split by triangle** (#610), one thread: elast3d 55.9 s to 36.2 s (n=3).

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
