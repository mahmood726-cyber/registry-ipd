# Paper 23: deviations

There was no protocol, so there is nothing to deviate from; the paper states that all analyses are post hoc. The real deviations from a clean design, all disclosed in the manuscript, are:

1. The time grid for the true-data study was changed after results were known (per-arm grid to a shared grid); earlier results are kept as sensitivity analyses (Supplementary note S1).
2. The endpoint-linking rule was written after results of a stricter match were known, and a second version after results of the first; no version-control dates.
3. The 28-dataset main set (at least 100 per arm) was defined by a size rule applied after per-arm-grid results were seen; all 50 are now shown in Table 2 (22 Dec 2026).
4. The engine's method and parameters were tuned on the same datasets used for evaluation (in-sample).
5. The no-reconstruction baseline and arm sizes of 50 and 400 were added to the simulation after the main results were known (23 December 2026, post hoc; Table 4c). The interval simulation was not extended.
6. 12_fetch_registry.py is not re-run because it would overwrite the dated registry snapshot (12 December 2026).
7. Signed bias, cohort-resampled intervals (Table 2b) and the signed difference for the 33 records were computed after the main results (23 December 2026), in response to a review; the cohort assignment is the analyst's reading of dataset labels.
