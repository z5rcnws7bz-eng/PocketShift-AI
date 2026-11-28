# Frozen 67-chain fit on an external human cohort

Nine new human apo chains passed sequence and structure screening against
all 67 training and 21 validation chains. We evaluated all eight frozen
fits separately on Set A and the combined cryo-EM Sets B+C of the ACF
study. [Study protocol](../../protocols/new_human_cohort.md) ·
[Source preprint](https://arxiv.org/abs/2610.00988) ·
[Pinned dataset](https://github.com/shaneraphel/geoaudit-cryptobench/tree/b2da11bfbf926861f91bbb8e3328fe4415e9c565/data/external)

| Source | Test chains | Structural components | Matched residues | Positives | Full fusion AP | Static geometry AP | Paired difference (95% component interval) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Set A | 7 | 3 | 1,963 | 147 | 0.183 | 0.226 | −0.044 (−0.068 to 0.083) |
| Sets B+C | 2 | 1 | 778 | 27 | 0.065 | 0.049 | +0.016 (one component) |

AP is averaged across chains within each stratum. The Set A interval
is descriptive with only three components. The two cryo-EM chains form
one component, so their contrast has no bootstrap interval. These results
leave the relative transfer performance uncertain. [All model metrics](heldout_metrics.json) ·
[Per-chain metrics](per_protein_metrics.json) · [Manuscript figure](../../manuscript/figures/external_human_cohort.png)

## Screening and model verification

The initial 70% CATH coverage rule yielded zero eligible chains. Before
accessing the new outcome files or calculating scores, the protocol was
amended to align all 23 eligible human chains directly against each
development chain and its mapped CATH domains. The nine surviving chains
had zero detected development links across 792 whole-chain and 1,161
domain comparisons. The screen excludes matches at TM-score ≥0.50,
normalized by the shorter chain for whole-chain comparisons and by the
development domain for domain comparisons. The graph also excludes
indirect paths into development and uses the available sequence and CATH
evidence. Development regions with missing domain assignments and
similarities below the cutoff leave residual uncertainty, as does
ESM-2 pretraining membership.

The recovered model parameters and replayed scores on the original 34
chains both matched their archived SHA-256 digests. We applied those
parameters and the original validation calibration maps to the external
apo structures. The resulting prediction file was hashed before retrieving
the source receptor and outcome files. All 174 source positives mapped
to matching observed apo residues. One observed comparison position
was absent from the source receptor. The labels are computational
apo–holo annotations defined by the source datasets.

## Audit files

- [CATH coverage screen](initial_cath_screen.json), [candidate dispositions](screening_membership.json), [coordinate and CATH evidence](candidate_evidence.json), and [human chain metadata](human_metadata.json)
- [Structural screening summary](screening_summary.json), [retained cohort](cohort.json), [development domains](development_domains.json), [whole-chain alignments](new_structural_pairs.csv.gz), and [domain alignments](domain_alignments.csv.gz)
- [Original 67-chain fit digests](../expanded_controls/prediction_lock.json), [recovered parameters](frozen_models.json.gz), [prediction lock](evaluation_lock.json), [residue-level predictions](predictions.json.gz), and [external label mapping](label_mapping.json)

## Reproduction

Prepare the original study and the expanded development inputs using the
[expanded-pool commands](../expanded_controls/README.md). Then run these
commands from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/prepare_new_cohort.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/screen_new_cohort_domains.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python scripts/evaluate_new_cohort.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/render_manuscript_figures.py
```

The first command records the empty CATH coverage screen. The second uses
the archived structural alignment tables by default. Pass
`--usalign /absolute/path/to/USalign` to recompute those tables with the
[pinned binary](../overlap/README.md). New evaluation outputs go to
`build/new_cohort/`. Exact coefficient checks require a numerical
environment that reproduces the archived fit digests.
