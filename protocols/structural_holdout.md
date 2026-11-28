# Retrospective structural holdout specification

The original human CryptoBench experiment remains the reference analysis.
This follow-up uses the same candidate cohort, original fold assignments,
observed apo coordinates, residue outcome definition, and frozen ESM-2
embeddings. The original test labels had already been evaluated before
this follow-up was conceived. Membership decisions for this rerun use
structure and accession evidence only.

Require CATH assignments covering at least 70% of a chain's observed Cα
positions. Build connected components across all eligible chains before
pruning any fold. Link two chains if they share an original sequence-family
component, any mapped CATH homologous superfamily, or a US-align score of
at least 0.50 when normalized separately to each observed chain. Reuse
the archived test-to-development alignments and run the same pinned
US-align search on the remaining eligible pairs. A connected component
can span several link types, including through a chain later discarded.
These criteria control observed homologous domains and strong global
similarity. Unmapped segments, remote analogs, and model-pretraining
exposure remain possible.

Keep eligible test entries in test. Remove their entire component from
development. Keep the remaining validation entries in validation and
remove their components from training. Leave other eligible training
entries in training. Never move chains between partitions or choose the
coverage or alignment thresholds based on model performance.

Fit the same eight model specifications, with fresh training standardization
and logistic coefficients. Select the static comparator and fit the
calibration maps using stricter validation only. Freeze the model and
test prediction digests before mapping stricter test outcomes. Bootstrap
the stricter connected components using the original seed and resample
count. If fewer than two test components remain, report point estimates
without a cluster interval. Compare the original frozen scores on the
same retained test structures descriptively to distinguish the change of
evaluation cohort from refitting under stricter development eligibility.
