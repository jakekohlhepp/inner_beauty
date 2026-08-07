# Cluster Rerun Playbook

## Scope

This guide covers the compute-intensive half of the pipeline after the
confidential preparation stages have produced the derived inputs. The complete
dependency graph is in `data_dependencies.md` and Longleaf-specific setup is
in `slurm_longleaf.md`.

## Data boundary

Raw transaction pulls and real private manifests stay in the authorized local
environment. Transfer only the derived inputs required by the selected cluster
stages. Do not copy private manifests, raw exports, credentials, or local path
configuration into the repository or job scripts.

## Preflight

Before submitting a production run:

1. Check out the exact commit to be evaluated and verify a clean working tree.
2. Restore `renv.lock` on a login node; compute nodes do not have internet
   access.
3. Confirm that every selected stage's required input exists.
4. Create the log and output directories used by the runner.
5. Set single-thread BLAS and a fixed locale for reproducible numerical output.
6. Record deliberate environment-variable overrides with the run metadata.

Recommended process-level settings:

```
OMP_NUM_THREADS=1
OPENBLAS_NUM_THREADS=1
MKL_NUM_THREADS=1
VECLIB_MAXIMUM_THREADS=1
R_DATATABLE_NUM_THREADS=1
LC_ALL=C
```

## Selecting stages

`run_all.R` owns the main `RUN_*` switches. A full cluster-side run normally
starts from the transferred estimation artifact and continues through
estimation, variance estimation, displays, validation, counterfactuals, and
final tables/figures.

When running only part of the DAG, disable upstream stages deliberately and
verify their saved outputs before submission. Do not rely on an old artifact
merely because it happens to exist.

The counterfactual sequence can also be run through
`run_counterfactuals.R` once its baseline inputs are current.

## Submission

A reproducible batch command activates the locked environment and sources the
runner from the project root:

```
Rscript -e 'source("renv/activate.R"); source("run_all.R")'
```

Use a saved Slurm wrapper outside version control when site-specific account,
partition, wall-time, or notification settings are needed.

## Parallelism

- The default PSO wage estimator can solve counties in parallel on supported
  Unix systems while preserving sequential results.
- L5 joint multistarts can run in parallel when enabled and no caller-owned
  mutable solver state is supplied.
- `07_vcov.R` parallelizes Jacobian columns with `JMP_MT_WORKERS`.
- Counterfactual row-level parallelism must not be combined casually with
  threaded BLAS or other nested parallelism.

Allocate cores for one parallel layer at a time and leave BLAS single-threaded.

## Checkpoints and restart

- `06_estimation.R` can consume a valid `06_bb_warmstart.rds` for BBsolve
  modes.
- It always writes `06_seeit_bb_next.rds` as a candidate future starting
  vector and never overwrites the committed `seeit_bb.rds`.
- `07_vcov.R` writes a Jacobian checkpoint before final assembly.
- Counterfactual warm-start tables must match the same model parameters and
  scenario definitions as the resumed run.

A checkpoint is a restart aid, not evidence that the underlying solution
passed convergence checks.

## Comparing a rerun

Compare the rerun against a clean baseline commit:

- compare tracked tables and deterministic data objects directly;
- inspect solver residuals, convergence flags, and warnings;
- compare RDS artifacts with object-aware tooling where serialization metadata
  may differ;
- do not require bit identity for rendered PNG files, which can contain
  device-dependent metadata;
- explain every intentional output change before promoting new artifacts.
