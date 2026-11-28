# Expanded external human evaluation

Use the versioned CryptoBank release to identify additional experimental
human apo–holo pairs with strong source-reported crypticity. Analyze this
source on its own because its ascertainment and endpoint differ from the
ACF external cohorts. Require unambiguous deposited chain identities,
human taxonomy and a single UniProt accession, an eligible apo construct,
a pinned RCSB 30% cluster, and usable Cα coordinates. Exclude all prior
PocketShift apo entries and accessions, including the earlier external
test. Freeze the source and screening manifest before inference.

Apply the existing 0.50 shorter-chain and development-domain-normalized
US-align cutoffs, exact sequence and accession matches, RCSB sequence
clusters, and all available CATH homologous superfamilies. Include every
one of the 67 training and 21 validation chains and compare against the
prior external cohort when identifying new families. Use transitive
whole-chain and sequence/CATH links among the candidate chains. Choose
one representative per retained structural component by prespecified
metadata and deterministic identifiers before accessing its residue
outcomes. Report the number of newly screened components and the number
with evaluable outcomes.

Reproduce the archived model and original-test score hashes. Generate
and lock all eight model predictions from apo inputs only. Evaluate
macro per-chain average precision and the paired full-fusion minus
static-geometry contrast with a 95% structural-component bootstrap
interval. Keep any outcome-mapping exclusions in the audit. Do not
substitute chains after seeing model results. Structural nonoverlap
is bounded by the reference domains and the chosen thresholds.

## Source eligibility and residue endpoints

Use two external source strata. From CryptoBank, require the released
positive classification and a selected pair score at least 0.50, two
distinct experimental PDB entries with the same construct sequence,
and zero nonpolymer entities in the apo source record. Map its released apo pocket residue identifiers onto the deposited apo
chain with exact author identifiers and residue identity. Use all observed
apo Cα positions as the candidate residue universe.

From the D3PM ligand-free/ligand-bound release, require distinct PDB
entries, source pocket RMSD at least 1.0 Å and a pocket volume increase
of at least 20%. Both deposited chains must match the source human
accession. Define the positive residues by 5 Å holo ligand heavy-atom
contacts, projected onto the apo chain by matched sequence positions.
Require a unique global construct alignment covering at least 80% of
each construct with at least 95% identity among aligned positions.
Evaluate identical, observed positions across both structures. Use the
holo ligand copy with the most observed contact residues, excluding ties
with different contact sets. Require at least 80% of its observed contact
residues to map and exclude a chain if the same ligand contacts the
projected site in the apo structure.
This is an external ligand-site localization endpoint for expanding
pockets. Keep it separate from the CryptoBank source-classified
cryptic sites and the earlier ACF evaluations.

Choose at most one candidate per apo PDB entry and UniProt accession
across both sources before alignment. Where the sources offer the same
accession, prefer the CryptoBank record. Within each source, prefer a
higher source field (selected score or pocket RMSD), then identifiers
in lexical order. Among structurally linked eligible members, prefer
CryptoBank, then the lexically first apo chain key. Use a minimum of
three mapped positive residues and at least one comparison residue for
either endpoint. Score chains with no evaluable mapping as attrition
and retain their reasons.
