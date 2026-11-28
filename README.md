# PocketShift AI

**Qevora Research · qevora.neuro**

PocketShift AI tests whether pretrained sequence embeddings and apo-derived
structural descriptors improve residue-level cryptic binding-site prediction.
The study uses a human subset of the official
[CryptoBench dataset](https://doi.org/10.17605/OSF.IO/PZ4A9) and a separate
structural comparison of two deposited human BACE1 structures.

## Results

- **Family audit.** The official folds share 14 RCSB sequence clusters at the
  30% identity threshold. Three cross the development–test boundary.
  The chosen human subset has zero overlap among the sequence-family components
  used in the study. It contains 156 training, 59 validation and 47 test
  structures. [Official family audit](results/study/family_audit.json)
- **Retrospective overlap audit.** 26 of 47 held-out chains had strong
  whole-chain similarity, a shared CATH homologous superfamily, or both in
  development. 46 of 47 constructs closely aligned to historical UniProtKB
  canonical sequences in the documented ESM-2 source-release period.
  Checkpoint-specific training membership remains unresolved.
  [Overlap audit](results/overlap/README.md)
- **Stricter structural holdout.** Refitting on the CATH- and
  US-align-screened cohort gave **0.245** macro AP for full fusion and
  **0.239** for static geometry. The paired gain was **0.006 AP** (95%
  component-bootstrap interval **−0.044 to 0.064**). This retrospective
  rerun retained 34 original test chains. [Stricter holdout](results/strict_holdout/README.md)
- **Expanded external human evaluation.** The frozen 67-chain models were
  scored on **20 additional structural components** using the same 5 Å holo
  ligand-contact projection rule for both sources. The full-fusion minus
  static-geometry difference was **+0.007 AP** in CryptoBank and
  **−0.002 AP** in D3PM. Both component intervals spanned zero.
  [Expanded results and audit](results/expanded_external_human/README.md)
- **Frozen external evaluation.** Nine human apo chains from an independent
  source passed the whole-chain and domain screen against all 67 training
  and 21 validation chains. Recovered parameters and original predictions
  matched the archived hashes. In Set A, full fusion scored **0.183 AP**
  versus **0.226** for static geometry, a difference of **−0.044 AP** (95%
  component interval **−0.068 to 0.083**). Two cryo-EM chains were reported
  separately. [External results and audit](results/new_cohort/README.md)
- **Expanded screened training pool.** Adding 12 structurally screened
  human chains grew the training pool to 67. On the same 34 test chains,
  the 64-chain controls gained **0.0068 AP** over their nested 55-chain
  controls. The full pool and the original 55-chain fit both rounded
  to **0.245 AP**. [Expanded pool and control results](results/expanded_controls/README.md)
- **Repeated size-matched controls.** On the same 34 test chains, full
  fusion averaged **0.296 AP** in 64 matched 55-chain controls, versus
  **0.245** for the filtered 55-chain fit. Nested 72-chain controls
  averaged **0.309**. The fixed-size effect had a test-component interval
  spanning zero. [Control results](results/size_controls/README.md)
- **Original held-out evaluation.** Full fusion reached **0.329** macro average
  precision versus **0.232** for the validation-selected static model.
  The paired gain was **0.097 AP** (95% family-bootstrap interval
  **0.044–0.153**). The incremental effect of the harmonic network
  beyond ESM-2 and static geometry was uncertain. Validation-based
  calibration did not improve full-model Brier error on this holdout.
  [Results and limitations](results/study/README.md)
- **Human BACE1.** Superposition of [3TPJ](https://www.rcsb.org/structure/3TPJ)
  and [3TPP](https://www.rcsb.org/structure/3TPP) aligned 375 matched chain-A
  Cα atoms with a 0.421 Å global RMSD. Pocket crypticity was not assessed.
  [Structural output](results/pilot/bace1_summary.json)

![Held-out macro average precision for the eight models](results/study/heldout_average_precision.png)

## Manuscript draft

Read the [draft manuscript](manuscript/manuscript.md), use the
[LaTeX source](manuscript/manuscript.tex), or browse the
[data-derived figures](manuscript/figures/).

## Reproduce the study

From the repository root, use Python 3.11 and GNU Make.

```sh
make setup-study
make notebooks
make test
```

Run the notebooks in numerical order. The executed results are included in
[the 21 notebooks](notebooks/). A new run writes notebooks to
`build/notebooks/` and regenerates artifacts under `build/study/`.
The first run uses about 82 MB of archived coordinate and ESM model inputs,
in addition to the 8 MB benchmark archive and the Python environment.
Raw data and pretrained weights are downloaded on demand.
On Apple Silicon, `make setup-study` selects NumPy's OpenBLAS wheel to avoid
floating-point flags observed with the Accelerate build on the study machine.

The [experiment specification](protocols/human_benchmark_v0.2.md) defines
the cohort, label mapping, model selection, calibration and inference.
The [input manifests](data/manifests/) preserve file hashes and the dated
family snapshot. The [pilot](results/pilot/) and
[initial literature review](literature/related_work.md) remain available.

Code is MIT-licensed. Cite CryptoBench, RCSB PDB and ESM-2 when reusing the
study. [Software citation](CITATION.cff)
