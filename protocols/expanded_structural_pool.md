# Expanded structurally screened training pool

Keep the original 34 structurally screened test chains and 21 validation
chains fixed. Additional candidates may come from original CryptoBench
development entries excluded because their annotations refer to multiple
apo chains. All modeled chains must map to a single human UniProt accession
with the original sequence and observed-coordinate eligibility. BACE1
remains reserved. Choose one chain per new apo entry after requiring CATH
coverage of at least 70% of observed Cα residues. Break ties by mapped
CATH coverage fraction, observed chain length, and chain identifier.
Project the upstream positive residues onto the chosen author chain.
Exclude candidates with zero mapped positives or zero comparison residues
using only training labels.

Screen the expanded candidates together with the original coverage-eligible
chains. Combine original sequence-family identity, observed CATH homologous
superfamily identity, and default US-align matches of at least 0.50 with
both chain-length normalizations. Compute all remaining alignments involving
new candidates and preserve source digests. Reserve complete components
touching a fixed test chain, then a fixed validation chain. Remove
training chains connected to either anchor. If additions create a component
containing both anchor types, remove all new candidates in that component
and screen the remaining graph again. Test and validation themselves
must remain separate under the expanded graph. Keep the smaller pool if
the structural evidence precludes expansion. These rules screen observed
relatedness, including transitive links, rather than proving the absence
of all remote homology or foundation-model training exposure.

Compare the original filtered 55-chain fit with 64 nested training-size
controls drawn from the expanded filtered pool. Choose 55 chains and a nested sample three chains smaller than the full
pool. Use largest-remainder counts in strata defined by source fold and
whether an entry came from the original or expanded cohort. Distinct draws
are required at both sizes. Match
mean observed Cα length to the expanded pool using the configured tolerance.
Also fit the full expanded pool as a descriptive reference. Refit all eight
model specifications with the same 21 validation and 34 test chains, and
freeze score digests before mapping test outcomes. Use paired component
bootstrap intervals and descriptive training-draw ranges as in the
previous analysis. Sample selection uses structural metadata and the
training eligibility rule. The comparisons reuse previously evaluated
test chains and can still depend on training composition.
