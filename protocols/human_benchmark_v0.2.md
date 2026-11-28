# Human CryptoBench experiment specification

The original CryptoBench partitions remain available for audit. The model
experiment uses a separately named human subset. Candidate chains are the
only annotated chains in their apo entry, map to a single human UniProt
accession and a versioned RCSB 30% sequence cluster, and have 40–700 standard
amino acids in the deposited construct. BACE1 is reserved for the separate
structural case. Family components connect RCSB cluster membership, exact
sequence, UniProt accession and co-occurring annotated apo chains across
the full source dataset. Test includes eligible official test chains.
Development removes all families found in official test. Validation uses
eligible train-0 chains. Training uses the remaining official development
folds after removing all validation families.

Use only observed Cα residues from model 1 of the apo chain, mapped by
label sequence position and author residue identifier. Select alternate
coordinates by occupancy with deterministic tie-breaking. Exclude
residues with ambiguous author correspondence or a nonmatching
construct residue. A positive is any author residue in the union of the
upstream apo pocket selections for that chain. Remaining observed
residues are comparison labels with possible unannotated positives.
Report mapping attrition, including any chain without observable positives.
Stage development residue vectors in a separate file before fitting.
Fitting, static baseline selection and Platt calibration read only this file. Write and hash held-out score files
before extracting held-out labels in the test evaluation stage.

Fit fixed C=0.1 standardized L2 logistic regression models for one-hot,
ESM-2, static contacts, full apo geometry, Gaussian network descriptors
and three feature fusions. The strongest of the two static models by
validation macro average precision is the primary comparator. Use
unweighted training residues. The primary metric is paired macro
per-protein average precision among test chains with observed positives
and comparison residues, where each chain is a distinct apo structure.
The primary effect is full fusion minus the selected static baseline.
Use 2,000 paired bootstrap resamples of complete family components and
a seeded approximate, two-sided family-level sign-flip test for the
three prespecified secondary ablation contrasts with Holm adjustment.
Report residue-weighted Brier score and reliability diagrams with
10 equal-width bins for development-calibrated scores. The fixed seed
is 20261128.

Gaussian network fluctuations are harmonic descriptors of a single
structure. They cannot establish an observed or simulated ensemble or
physical opening probabilities. This study audits sequence-family
overlap under its defined rule. Structural homology and ESM pretraining
overlap are outside this definition. Review those limitations before
using results as confirmatory evidence.
