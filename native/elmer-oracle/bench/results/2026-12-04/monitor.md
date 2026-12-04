# Monitor summary, 2026-12-04 window

`monitor.sh` sampled the host every 5 s through the window (02:05 to 04:55 EST),
pinned to cpu 15, outside the benchmark cpus. Each sample records the 1-minute
load average, per-cpu busy, the benchmark processes, and every other process
using 10% or more of a cpu (`pidstat`), with the cpu it was last seen on.

- **Foreign on 0-7/16-23:** cpu-seconds used by other processes on the
  benchmark cpus (0-7) or their SMT siblings (16-23), estimated as busy% x 5 s
  per sample. Elmer processes of the run are excluded.
- **Share:** that time over the 8 benchmark cpus' total time while the case ran.
- **Foreign elsewhere:** the same, on the other cpus.
- **Max load:** the highest 1-minute load average seen, which includes the run's own 8 workers.

The raw log (540 KB) is kept outside the repo.

| Arm | Case | Time sampled (s) | Max load | Foreign on 0-7/16-23 (cpu-s) | Share | Main foreign processes there | Foreign elsewhere (cpu-s) |
|---|---|---:|---:|---:|---:|---|---:|
| fortran-omp | heat3d | 60 | 4.0 | 0.0 | 0.00% | none | 4 |
| fortran-omp | elast3d | 300 | 7.7 | 14.7 | 0.61% | beam.smp 13, claude 1, nordvpnd 1 | 5 |
| fortran-omp | poisson2d | 605 | 10.1 | 30.1 | 0.62% | beam.smp 25, qemu-system-x86 5, claude 1 | 40 |
| fortran-omp | ns2d | 250 | 8.2 | 2.5 | 0.13% | chrome 1, beam.smp 1, orca-ide 1 | 9 |
| fortran-omp | eigen3d | 785 | 11.1 | 21.4 | 0.34% | beam.smp 18, chrome 2, qemu-system-x86 1 | 18 |
| rust-omp-threaded | heat3d | 95 | 9.6 | 2.3 | 0.30% | beam.smp 2 | 0 |
| rust-omp-threaded | elast3d | 200 | 11.3 | 26.3 | 1.64% | beam.smp 26, qemu-system-x86 1 | 7 |
| rust-omp-threaded | poisson2d | 885 | 14.2 | 7.3 | 0.10% | beam.smp 3, qemu-system-x86 2, orca-ide 2 | 2 |
| rust-omp-threaded | ns2d | 595 | 9.5 | 20.6 | 0.43% | beam.smp 20, orca-ide 1 | 5 |
| rust-omp-threaded | eigen3d | 1250 | 22.0 | 80.8 | 0.81% | beam.smp 47, gzip 25, qemu-system-x86 7 | 11 |
| rust-omp-main | heat3d | 45 | 8.9 | 3.8 | 1.04% | beam.smp 4 | 0 |
| rust-omp-main | elast3d | 140 | 6.9 | 3.8 | 0.34% | beam.smp 4 | 0 |
| rust-omp-main | poisson2d | 430 | 11.0 | 22.6 | 0.66% | beam.smp 22, qemu-system-x86 1 | 3 |
| rust-omp-main | ns2d | 145 | 4.7 | 1.6 | 0.14% | beam.smp 2 | 1 |
| rust-omp-main | eigen3d | 420 | 7.1 | 13.6 | 0.40% | beam.smp 12, qemu-system-x86 2 | 1 |
| fortran-mpi | heat3d | 65 | 6.3 | 1.1 | 0.21% | qemu-system-x86 1 | 8 |
| fortran-mpi | elast3d | 190 | 11.9 | 0.6 | 0.04% | orca-ide 1 | 20 |
| fortran-mpi | poisson2d | 760 | 13.9 | 22.3 | 0.37% | beam.smp 11, nordvpnd 4, cot_parser 3 | 250 |
| fortran-mpi | ns2d | 225 | 13.1 | 1.2 | 0.06% | orca-ide 1, kcompactd0 1 | 16 |
| fortran-mpi | eigen3d | 485 | 15.3 | 3.7 | 0.09% | qemu-system-x86 2, orca-ide 1, claude 1 | 24 |
| rust-mpi | heat3d | 65 | 9.4 | 0.0 | 0.00% | none | 18 |
| rust-mpi | elast3d | 180 | 11.7 | 1.1 | 0.08% | qemu-system-x86 1 | 9 |
| rust-mpi | poisson2d | 780 | 15.2 | 44.6 | 0.71% | cot_parser 18, beam.smp 14, nordvpnd 5 | 213 |
| rust-mpi | ns2d | 220 | 17.9 | 7.3 | 0.42% | beam.smp 4, kcompactd0 3, qemu-system-x86 1 | 18 |
| rust-mpi | eigen3d | 485 | 19.0 | 1.3 | 0.03% | orca-ide 1, claude 1 | 49 |
