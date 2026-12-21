# Documentation Guide

The tracked documentation describes the current public code and its reproducible
execution. Dated audits, implementation proposals, debugging journals, and
project-status logs are intentionally excluded.

## Start here

- `data_dependencies.md` - end-to-end pipeline graph, runners, inputs, and outputs
- `prep_data_pipeline.md` - preparation runner and rebuild rules
- `mk_tasks_cosmo_summary.md` - confidential task-construction stage and its public interface
- `02_estimation_walkthrough.md` - structural-estimation stages and outputs
- `murphy_topel_standard_errors.md` - joint Murphy-Topel standard errors for
  demand parameters and wage premiums
- `parameter_draw_counterfactuals.md` - counterfactual uncertainty from
  parameter draws (`23a`-`23c`)

## Data and privacy boundary

- `private_manifests.md` - schemas and local setup for confidential cleaning rules
- `legacy_import_data_issue.md` - aggregate rationale for excluding unreliable
  imported transaction history

Real private manifests and confidential raw inputs are never tracked. Synthetic
manifest examples live under `mkdata/manual_rules/examples/`.

## Numerical solvers and counterfactuals

- `structural_solver_speedups.md` - structural solver architecture, defaults,
  fallbacks, and interior-share penalty
- `counterfactual_tolerances.md` - counterfactual wage/price solver ladder,
  convergence metrics, and canonical defaults
- `price_solver.md` - shared Lambert-W price best-response solver and modeling scope
- `worker_type_clustering.md` - worker-type clustering and cut-height rule

## Execution

- `cluster_rerun_playbook.md` - reproducible cluster-side rerun procedure
- `slurm_longleaf.md` - Longleaf environment, Slurm controls, and data-transfer boundary

## Conventions

- `STYLE_GUIDE.md` - coding conventions
- `manuscript_terminology.md` - canonical terminology used in tables and figures

## Maintenance rule

A tracked document should explain current behavior, configuration, inputs,
outputs, invariants, or reproducibility requirements. Temporary plans, audit
responses, fixed-bug narratives, experimental logs, and dated output snapshots
belong outside the public repository.

When code paths or defaults change, update the corresponding current-state
document in the same commit and run the repository's Markdown-link check.
