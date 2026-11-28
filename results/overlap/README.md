# Structural and historical sequence audit

This follow-up used the 47 held-out and 215 development chains in the
original frozen human cohort. The original cohort, scores, model, and
primary comparison were reused. The findings below are retrospective.
Retrieval of CATH and UniSave records took place on 2026-11-28.

| Check | Evidence |
| --- | --- |
| Whole-chain structural similarity | 10,105 default US-align comparisons. 256 pairs reached TM-score ≥0.50 when normalized to each chain separately. These pairs involved 22 test chains. |
| CATH homologous superfamily | An assignment was available for 35 test and 149 development chains. An observed domain in 19 test chains shared a CATH superfamily with development. |
| Combined evidence | 26 of 47 test chains had at least one flag, including 15 with both. Among the 21 without either observed flag, seven lacked a qualifying CATH mapping. |
| Historical sequence availability | Every test UniProt accession had a canonical sequence in UniProtKB release 2021_04. Eleven deposited constructs were exact contiguous matches, including two exact full matches. Forty-six aligned at ≥95% identity and ≥90% construct coverage. |
| ESM‑2 checkpoint membership | The model authors identify UniRef 2021_04 as the source release. Historical canonical matches indicate possible sequence exposure. Actual checkpoint membership is unresolved. |

Post hoc mean AP was 0.416 versus 0.272 (full fusion versus static geometry)
among the 26 structurally flagged chains, and 0.205 versus 0.166 among the
14 chains with CATH coverage and neither flag. Those groups can differ in
difficulty, label prevalence, and structure coverage. They do not constitute
a prospective test on novel folds. The whole-chain cutoff identifies
similar topology. The CATH criterion identifies shared annotated
homologous superfamilies. Both miss some kinds of remote relatedness.

## Source artifacts

- [Summary and frozen prediction digests](overlap_summary.json)
- [All structural alignments](structural_pairs.csv.gz)
- [Observed CATH assignments and API response hashes](cath_chain_domains.json)
- [UniSave entry versions, sequence match measurements, and source hashes](unisave_history.json)

RCSB mmCIF inputs are pinned by the [study manifest](../../data/manifests/study_inputs.json).
The [PDBe mapping API](https://www.ebi.ac.uk/training/online/courses/exploring-pdb-entry/pdb-entry-overview/domains/)
and [UniSave](https://doi.org/10.1093/bioinformatics/btl105) are public resources.
The [ESM authors’ release clarification](https://github.com/Biohub/esm-archive/discussions/388)
and [UniRef source release archive](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2021_04/uniref/)
document how the audit release was chosen.

## Reproduce the audit

From the repository root. This uses a C++ compiler and the Python study environment.

```sh
make setup-study
mkdir -p build
git clone https://github.com/pylelab/USalign.git build/USalign-source
git -C build/USalign-source checkout 23f14ffcf8647f2dc1c0e01043db3a7f3a661c28
c++ -O3 -DNDEBUG -o build/USalign-source/USalign build/USalign-source/USalign.cpp
.venv/bin/python scripts/audit_overlap.py --usalign build/USalign-source/USalign
```

The script writes to `build/leakage/`. The archived figures can be rebuilt
after regenerating the study notebook artifacts.

```sh
make notebooks
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/render_manuscript_figures.py
```
