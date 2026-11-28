# PocketShift AI

**Qevora Research · qevora.neuro**

PocketShift AI investigates whether sequence embeddings and apo-derived
conformational descriptors improve cryptic binding-site predictions over
static structure baselines. The first release is a reproducible computational
pilot using the official [CryptoBench dataset](https://doi.org/10.17605/OSF.IO/PZ4A9)
and two deposited human BACE1 crystal structures.

## Pilot findings

- **CryptoBench.** All 1,107 apo PDB IDs appeared exactly once across the
  published partitions, including 222 test entries. The audit found no
  UniProt accession crossing partitions. Six holo PDB IDs were shared across
  partitions, and one PDB ID was used as a development apo structure and a
  test holo structure. None of these shared PDB IDs reused the same
  deposited author chain across partitions. Sequence and structural family
  independence remain unverified.
  [Audit output](results/pilot/cryptobench_audit.json)
- **Human BACE1.** Superposition of [3TPJ](https://www.rcsb.org/structure/3TPJ)
  and [3TPP](https://www.rcsb.org/structure/3TPP) aligned 375 matched
  chain-A Cα atoms with a global RMSD of 0.421 Å. Both structures carry
  reported construct mutations. The result describes the two coordinate
  sets. Pocket crypticity was not assessed.
  [Structure summary](results/pilot/bace1_summary.json) · [Source table](results/pilot/bace1_residue_displacement.csv)

![Per-residue displacement of matched human BACE1 Cα atoms after superposition](results/pilot/bace1_displacement.png)

## Reproduce the pilot

From the repository root, use Python 3.11 and GNU Make.

```sh
make setup
make pilot
make test
make notebooks
```

The first run downloads five pinned inputs from OSF and RCSB into
`data/raw/`. Subsequent runs verify local checksums. The commands write
analysis artifacts to `build/results/` and executed notebooks to
`build/notebooks/`. This pilot was run on Apple Silicon using Python 3.11.
Its direct dependencies are pinned. Transitive dependencies are resolved by
pip. The [input manifest](results/pilot/input_manifest.json) records hashes,
source URLs and license information for the data used.

## Research status

The [research protocol](protocols/research_protocol.md) and
[statistical analysis plan](protocols/statistical_analysis_plan.md) are
drafts. [Related work](literature/related_work.md) records the initial
literature review. Benchmark-wide residue mapping, protein-family
leakage checks, baseline reproduction, model training, uncertainty
calibration and held-out evaluation remain pending. The six executed
notebooks cover the work in this pilot. The planned 21-notebook study and
publication deliverables require results from the remaining phases.

Code is MIT-licensed. Cite CryptoBench and the original PDB depositions when
reusing the pilot. [Software citation](CITATION.cff)
