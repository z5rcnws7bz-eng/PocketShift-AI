# PocketShift AI research protocol

**Status** · Draft for researcher and faculty review, version 0.1.0. The public
pilot freezes its five input hashes. The scientific study protocol has not been
registered.

## Research question

Does a model combining static apo structures, pretrained sequence embeddings
and apo-derived conformational descriptors improve residue-level cryptic
binding-site prediction over a development-selected static baseline? How
reliable are the resulting scores under protein-family shift?

The research hypothesis is an increase in macro per-protein average precision.
The null is no improvement. Calibration, feature ablations and distribution
shift are separate outcomes. BACE1 is a human Alzheimer's-associated case study
for structural quality control and later exploratory analysis.

## Scope and gates

| Phase | Pilot status | Evidence required for completion |
| --- | --- | --- |
| Literature and data | Five inputs retrieved and verified. Seed review recorded. | Complete novelty screening and approve a dated protocol before modeling. |
| Benchmark integrity | Verified full membership and audited identifier reuse. | Trace chain-to-entity equivalence, audit sequence and structural families, resolve residue mapping and exclusions, and freeze the label policy. |
| Baselines and features | Pending benchmark integrity. | Fit comparable sequence and apo-structure baselines. Record feature provenance and eligibility for each ablation. |
| Modeling and uncertainty | Pending. | Freeze model selection and calibration, preserve held-out predictions, then compute and independently verify metrics. |
| Alzheimer's case studies | BACE1 structural pilot executed. | Review construct effects, justify crypticity criteria, and vet any additional case separately. |
| Publication | Pending experimental evidence. | Link figures, tables and numerical claims to source artifacts, then obtain researcher review. |

## Data lineage

The official CryptoBench apo IDs and five partitions remain unchanged.
The PDB-level overlaps involve different deposited author-chain identifiers.
Chain IDs alone cannot rule out equivalent entities, sequence overlap or
structural homology. Treat holo coordinates and ligand-derived
annotations as label evidence only. Use apo-only predictor inputs and audit
pretraining and comparator dataset overlap separately when provenance permits.

Public annotations combine development and test entries in one JSON file.
The pilot parses identifiers and partition metadata while skipping held-out
residue annotations in the analysis. A confirmatory study should stage
development inputs and sealed test labels separately before model development
and record the model and data digests before unsealing.

## BACE1 methods

Compare chain A, model 1 of human BACE1 entries [3TPJ](https://www.rcsb.org/structure/3TPJ)
and [3TPP](https://www.rcsb.org/structure/3TPP). Check the deposited UniProt
reference, explicit polymer entity, identical deposited construct sequences
and shared author residue numbering. For alternate Cα atoms choose the highest
occupancy, then the blank identifier followed by alphabetical order. Fit the
holo structure to the apo structure using a proper-rotation least-squares fit
over all matched Cα coordinates. Record unmatched construct positions,
per-residue displacements and global RMSD. Local changes are descriptive
because these are two crystal snapshots of an engineered construct.

The benchmark training partition contains a BACE1 entry under the same
UniProt accession. This case therefore cannot validate generalization to an
unseen protein family without explicitly excluding BACE1 and related proteins
from model development. [Primary crystallography paper](https://doi.org/10.1107/S0907444911047251)
