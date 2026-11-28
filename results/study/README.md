# Human CryptoBench held-out study

The full fusion model reached **0.329 macro per-protein average precision**
over 47 held-out human apo structures. The static geometry comparator,
selected on validation, reached **0.232**. The paired improvement was
**0.097 AP** with a **95% family-bootstrap interval of 0.044–0.153**
across 46 held-out family components.

| Model | Held-out macro AP |
| --- | ---: |
| Constant score | 0.088 |
| Residue identity | 0.137 |
| ESM-2 embeddings | 0.293 |
| Static contact counts | 0.184 |
| Static geometry | 0.232 |
| Harmonic network | 0.136 |
| ESM-2 and static geometry | 0.322 |
| Static geometry and harmonic network | 0.236 |
| Full fusion | 0.329 |

Adding harmonic network features to ESM-2 plus static geometry changed
AP by **+0.006** (95% interval **−0.002 to +0.015**, Holm-adjusted
approximate p = **0.188**). The interval includes no improvement.
Validation-fitted calibration increased full-model held-out Brier error
from **0.05692 to 0.05724**. The probability calibration exercise therefore
did not improve that metric for full fusion.

## Split and measurement

All 1,281 annotated apo author chains from 1,107 structures mapped to RCSB
polymer entities. Two chains lacked a 30% sequence cluster. Fourteen
observed clusters crossed official partitions, including three that crossed
the official test/development boundary. The human model cohort retains the
eligible original test records. Development uses 156 training and
59 validation structures after enforcing the family-component filters.
The study has zero shared groups under the stated definition. Distinct
30% sequence clusters can still share remote homology. The subsequent
audit found 26 of 47 held-out chains related to development by global
structural similarity or CATH homologous superfamily. Historical sequence
exposure was plausible, and checkpoint-specific membership remains
unresolved. [Retrospective audit](../overlap/README.md)

The held-out evaluation counted 13,398 observed residues, including 945
mapped positive annotations. Five annotated positive identifiers were
unmatched. Unannotated observed residues may include uncharacterized
positives. These metrics describe the eligible human subset of CryptoBench,
not the complete benchmark or an independent Alzheimer-specific test.
The BACE1 comparison and the GSK3B and CDK5 structure catalog are exploratory.

## Artifacts

- [Official sequence-family audit](family_audit.json) and [cohort description](cohort_summary.json)
- [Model results and calibration](heldout_metrics.json), [per-protein AP](per_protein_ap.json) and [label mapping](test_label_mapping.json)
- [Frozen test predictions](frozen_test_scores.json.gz), [fitted parameters](frozen_models.json.gz) and [cohort membership](cohort.json.gz)
- [Holdout lock](evaluation_lock.json) and [reproducibility audit](reproducibility_audit.json)
- [Held-out performance plot](heldout_average_precision.png) and [reliability plot](heldout_calibration.png)
- [Experiment specification](../../protocols/human_benchmark_v0.2.md) and [input digests](../../data/manifests/study_inputs.json)

The model files are JSON compressed with gzip. The holdout lock hashes the
decompressed JSON bytes.
