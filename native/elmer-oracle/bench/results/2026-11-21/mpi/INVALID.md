# Invalid: every rank ran on one core

These MPI runs used `mpirun --cpu-set 0-7 --bind-to core`, which binds no
rank (`--report-bindings`: "not bound"). Each rank's single OpenMP thread,
under `OMP_PROC_BIND=true` and `OMP_PLACES=cores`, was then pinned by libgomp
to the first core of its mask, so all 8 ranks shared core 0.

The timings measure one core, not 8 ranks. They are kept for the record but
are not a baseline. `run.sh` now binds one rank per cpu (`--cpu-list CPUS
--bind-to cpu-list:ordered`, `OMP_PROC_BIND=false`); the MPI baseline is
re-taken in the quiet window.
