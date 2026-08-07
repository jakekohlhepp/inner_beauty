# Private rule manifests

Source-specific cleaning and figure-selection values are confidential. They
must be stored in `mkdata/private_rules/`, which is ignored by Git, or in a
directory selected with `JMP_PRIVATE_RULES_DIR`. The public repository tracks
only synthetic schemas under `mkdata/manual_rules/examples/`.

## Required files

| Private filename | Consumer | Purpose |
|---|---|---|
| `transaction_record_exclusions.csv` | `00_mk_tasks_cosmo.R` | Verified record exclusions keyed by source row order and an expected price bound. |
| `price_unit_corrections.csv` | `00_mk_tasks_cosmo.R` | Business-specific price-unit corrections. |
| `service_description_corrections.csv` | `00_mk_tasks_cosmo.R` | Stable raw-description corrections applied before classification. |
| `service_classification_overrides.csv` | `00_mk_tasks_cosmo.R` | Service-specific classification substitutions. |
| `legacy_import_cutoffs.csv` | `00_mk_tasks_cosmo.R` | Location-specific transition dates for unreliable imported history. |
| `appointment_id_splits.csv` | `prep_00_compile_transactions.R` | Appointment identifiers that must be separated across dates. |
| `business_absence_assertions.csv` | `prep_00_compile_transactions.R` | Expected post-filter row counts for known source-only businesses. |
| `substitution_figure_examples.csv` | `20_substitution.R` | Private firm-quarter selections and public figure settings. |

Each consumer validates required columns and duplicate keys before applying a
rule. Missing private manifests stop confidential-data stages with a clear
error; public aggregate stages remain usable without them.

## Local setup

Keep real manifests out of version control. Either place them at the default
ignored path:

```text
mkdata/private_rules/
```

or set a machine-local environment value:

```text
JMP_PRIVATE_RULES_DIR=<path outside the repository>
```

`JMP_PREP_OUTPUT_DIR` and `JMP_COMPILED_TRANSACTIONS_PATH` may also be set for
isolated reproduction runs. No machine-specific absolute path belongs in a
tracked file.

Before publishing, confirm that Git does not track anything under the private
directory and compare each tracked example header with its corresponding
private file.
