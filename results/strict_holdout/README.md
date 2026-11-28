# Retrospective structural holdout

The stricter split retained 55 training, 21 validation, and 34 test chains.
Among the 3,739 retained cross-partition pairs, none shared an original
sequence-family component, mapped CATH homologous superfamily, or minimum
bidirectional TM-score of at least 0.50. All retained chains had at least
70% of observed Cα positions covered by CATH assignments. The split
used all 15,753 pair comparisons among 178 coverage-eligible chains and
preserved original fold roles. Related development chains were removed.

After refitting, full fusion achieved **0.245 macro AP** against **0.239**
for validation-selected static geometry. The paired gain was **0.006**
(95% component-bootstrap interval **−0.044 to 0.064**, 28 components).
Static geometry plus harmonic descriptors had the highest observed macro
AP, **0.249**. On the same 34 test chains, the original frozen full and
static models scored **0.334** and **0.232**. That matched comparison is
descriptive. Removing related chains also reduced and changed development
data, so the observed change cannot be attributed to one factor alone.

The 34 test chains and their label definitions come from the original
public holdout. The rerun is a retrospective sensitivity analysis. The
coverage and alignment rules leave some domain similarities unresolved,
and ESM-2 training membership remains unknown.

## Artifacts

- [Split summary](split_summary.json), [all candidate dispositions](split_membership.json), and [eligible structural pairs](structural_pairs.csv.gz)
- [Held-out metrics](heldout_metrics.json), [per-protein AP](per_protein_ap.json), and [original-model comparison on the same test chains](matched_test_comparison.json)
- [Frozen cohort](cohort.json.gz), [model parameters](frozen_models.json.gz), [test scores](frozen_test_scores.json.gz), and [evaluation lock](evaluation_lock.json)
- [Experiment specification](../../protocols/structural_holdout.md) and [manuscript figure](../../manuscript/figures/strict_holdout.png)

## Reproduce

From the repository root, run the original notebooks to build the frozen
apo feature caches, then freeze and rerun the stricter split.

```sh
make setup-study
make notebooks
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/rerun_structural_holdout.py --split-only
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/rerun_structural_holdout.py
```

The rerun reads the compressed alignment archive, writes under
`build/strict/`, and uses the same model implementations as the
original study. Pass `--usalign /absolute/path/to/USalign` to recompute
the additional comparisons with the [pinned US-align build](../overlap/README.md).
