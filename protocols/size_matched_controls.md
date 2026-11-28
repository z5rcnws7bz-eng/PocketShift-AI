# Size-matched controls for the structural holdout

This retrospective sensitivity analysis reuses the 34 test chains and 21
validation chains from the structural holdout. Eligibility, model features,
regularization, annotation definition, and calibration procedure are unchanged.
The training pool comprises the 55 retained training chains and the 33
coverage-eligible original training chains removed because their connected
components were assigned to test. Components assigned to the fixed validation
set remain excluded. The controls intentionally allow training relatives of
test chains. The resulting scores are diagnostic rather than estimates from a
structurally separated evaluation.

Draw 64 distinct training samples of 55 chains. Match the structural holdout's
counts from each original source fold and its mean observed Cα count within
5%. For each sample, draw a nested extension to 72 chains. Allocate the larger
sample by rounding the original source-fold proportions with the largest
remainder method. Apply the same mean observed Cα tolerance. Match the
fraction of chains belonging to test-linked components within three percentage
points between paired sizes. Random membership uses only fold, chain length,
and component information. A separate descriptive reference uses all 88
eligible training chains with the same fixed validation and test sets.

Fit all eight original model specifications in each arm. Use the same full
fusion and static geometry models for the prespecified comparison across arms.
Record validation-selected comparators separately. Freeze the model and
prediction digests for every fit before loading test labels for this replay.
Report the mean and central 95% range across training draws. This range measures
draw-to-draw variability. For paired effects, average per-chain differences
across draws and bootstrap the 28 stricter test components. Report full-model
AP, static-geometry AP, and full-minus-static AP. These intervals condition on
the realized training draws and do not treat test chains as independent draws.

The difference between 55-chain controls and the filtered 55-chain model
measures the change associated with the filtering policy at matched size.
The nested 72-minus-55 contrast estimates the effect of adding chains within
a pool that permits test relatives. The comparisons do not identify an
individual causal mechanism or estimate a clean 72-chain model. Related
training examples, family composition, and other properties still vary.
