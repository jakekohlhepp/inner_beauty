# Legacy Import Duration Reliability

## Publication-safe summary

A small subset of locations contains historical transactions imported from an
earlier point-of-sale system. Before a location-specific transition month,
appointment durations are concentrated at placeholder values and do not
represent time spent providing services. The task-construction stage excludes
those pre-transition records.

The source-specific location identifiers and transition dates are confidential.
They live in the untracked `legacy_import_cutoffs.csv` private manifest rather
than in source code or public documentation. The tracked synthetic example
shows the required schema without reproducing a real identifier or cutoff.

## Aggregate evidence

The exclusion is supported by a common transition pattern across the affected
records:

- short-duration shares fall sharply and remain low after a transition month;
- booking-system fields begin appearing at or near that transition;
- duration and total appointment time are unreliable in the earlier records;
- locations without this pattern begin with plausible appointment durations.

Together, these checks support treating the earlier rows as imported history
rather than normal appointments. The rule removes only records before each
validated transition and retains later records unchanged.

## Reproducibility and review

`00_mk_tasks_cosmo.R` validates the private manifest schema, requires one cutoff
per listed location, parses every cutoff as a date, and reports only aggregate
rows and locations removed. Authorized researchers can reproduce the exclusion
with the confidential raw data and private manifests. Public users can inspect
the implementation and synthetic schema without access to source identifiers.

Detailed firm-level diagnostics, dates, counts, and identifier prefixes are
intentionally excluded from the public repository.
