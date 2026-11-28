# Draft statistical analysis plan

The confirmatory estimand is the paired change in macro per-protein average
precision between the full multimodal model and the strongest static apo
baseline selected on development data. Use AP as the non-interpolated
precision–recall step integral. Score both models on the same annotated
residues and identical proteins. Define how multiple chains and holo
counterparts are aggregated before fitting. Exclude proteins with no evaluable
positive residues from the primary estimand and report them and coverage
explicitly. Treat unobserved or unmapped residues as missing. The remaining
negative-label policy requires a residue-label audit.

Use the four official development folds to select baselines and tune
hyperparameters. Use validation predictions or a separate group-disjoint
development partition for calibration. Freeze feature definitions, exclusions,
comparison cohorts, random seeds and the primary analysis before held-out
prediction. Restrict comparisons with external tools to common subsets and
record differences in training provenance and score granularity.

Report the absolute AP difference with a 95% percentile interval using a
paired family-cluster bootstrap that resamples whole clusters and retains all
proteins within each sampled cluster. Freeze the clustering rule before test
evaluation. Pre-specify the resample count and seed. Report secondary metrics
including Brier score, calibration plots and coverage versus error, along with
Holm-adjusted p-values for any predeclared secondary hypothesis-test family.
Use a separate family-held-out sensitivity analysis where feasible. Report
uncertainty or insufficient support where sample size limits inference.

A BACE1 case study provides descriptive structural evidence. Disease-specific
predictive performance requires an independent labeled disease cohort.
