# Task Construction (`00_mk_tasks_cosmo.R`)

## Purpose

`00_mk_tasks_cosmo.R` converts confidential compiled transactions into the
task-level dataset consumed by the public analysis pipeline. It is the only main
pipeline stage that combines the compiled transaction pull, private cleaning
rules, service classifications, geographic mappings, and task-duration
allocation.

The stage can run only in an authorized environment with the confidential
inputs and private manifests. Downstream code consumes its saved outputs.

## Inputs

- `JMP_COMPILED_TRANSACTIONS_PATH`, or
  `file.path(CONFIG$raw_data_base, "compiled_trxns.rds")`
- `classified_descriptions.rds` under `CONFIG$prep_output_dir`
- an authorized manual-review mapping under `CONFIG$raw_data_path`
- ZIP-to-county crosswalks under `CONFIG$raw_data_path`
- `county_census_pop.rds` under `CONFIG$prep_output_dir`
- private rule manifests resolved by `private_rule_path()`:
  - `transaction_record_exclusions.csv`
  - `price_unit_corrections.csv`
  - `service_description_corrections.csv`
  - `service_classification_overrides.csv`
  - `legacy_import_cutoffs.csv`

See `private_manifests.md` for manifest schemas and local setup.

## Processing sequence

1. Load compiled transactions and retain the supported hair-service industries.
2. Add monthly and weekly time indices.
3. Apply verified record exclusions and price-unit corrections from private
   manifests.
4. Load service classifications, apply description corrections and stable-key
   classification overrides, and attach approved manual-review matches.
5. Validate that retained services are classified.
6. Estimate average single-task durations, expand multi-task services to one row
   per task component, and allocate appointment duration proportionally.
7. Remove legacy-import rows before each private transition date.
8. Convert six source categories to five analysis categories by folding
   Extensions into Blowdry/Style/Treatment.
9. Add quarter/year fields and impute zero durations with the corresponding
   quarter-task mean.
10. Map location ZIP codes to counties, merge county-year population, and remove
    zero-revenue firm-quarters.
11. Create the customer demographic flags used downstream.

## Outputs

The script writes, under `CONFIG$prep_output_dir`:

- `00_tasks_cosmo.rds` - cleaned task-level transactions
- `01_keytask.rds` - the five task identifiers and display labels

It does not export an example CSV.

## Validation and failure behavior

The script stops when a required private manifest or source file is absent,
manifest keys are duplicated, source rows do not match the rule assertions,
classifications are missing, task flags are invalid, or geographic/population
joins violate their expected invariants. Private identifiers and cutoff dates
remain outside the tracked repository.

## Downstream use

`01_build_data.R` consumes `00_tasks_cosmo.rds` to construct the descriptive
and estimation branches. The main pipeline then builds worker types,
estimation-ready matrices, structural estimates, validation outputs, and
counterfactuals from those derived artifacts.
