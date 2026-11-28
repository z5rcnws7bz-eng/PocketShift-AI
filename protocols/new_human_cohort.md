# Frozen-model evaluation on new human structures

Evaluate the frozen 67-chain training fit on independent source records.
Use the post-CryptoBench Set A and the separately curated cryo-EM Sets B+C
from the ACF study. Analyze Set A and Sets B+C separately. Preserve the
published residue annotations with their respective definitions and
record that these are computationally assigned apo–holo labels.

Before scoring, exclude previously used PocketShift apo entries and
UniProt accessions. Require a single human UniProt accession, the original
construct and observed-coordinate rules, an RCSB 30% sequence cluster,
and CATH coverage of at least 70% of the observed Cα atoms. Compare
eligible candidates with all 67 training and 21 validation chains.
Screen shared sequence clusters, sequences, UniProt accessions, CATH
homologous superfamilies, and default US-align pairs with both
length-normalized TM-scores at least 0.50. Include candidate-to-candidate
links so an indirect connection also excludes a candidate. Record coverage
attrition and use surviving structural components for paired intervals.

Reconstruct original parameters only from frozen development inputs and
require an exact match to the archived 67-chain model hash. Apply those
parameters and calibration maps to apo features with no new fitting or
selection. Freeze predictions before retrieving source receptor and label
files. After that lock, map labels by each source's integer author residue
number and amino-acid identity. Ambiguous collapsed IDs are excluded.
Evaluate the shared, resolved receptor residue universe with macro
per-protein AP and the same static-geometry comparator. Use a component
bootstrap only when two or more independent components are represented.
Report small-cohort results as descriptive, including any empty source
strata. The criteria bound observed structural relatedness and leave
remote similarities and ESM-2 pretraining exposure unresolved.

## Domain-screen amendment before prediction

The deposited external chains had no adequate PDBe CATH assignments.
The original 70% requirement was therefore evaluated and reported as an
empty coverage screen. The separate domain-screened analysis retains
valid human chains without requiring assignment of their own CATH domains.
It aligns every candidate with each annotated development domain and with
every whole development chain. Development domain coordinates use the
archived PDBe CATH segments and study-observed Cα atoms. Domains with
fewer than 20 observed positions are ineligible for alignment. Exclude
candidate–domain matches when the domain-normalized TM-score is at least
0.50. For whole-chain comparisons, also exclude short-chain-normalized
TM-scores of at least 0.50 to guard against matching a shorter chain to
part of a larger chain. These rules supplement the shared-identity and
homologous-superfamily checks where assignments exist. Resolve transitive
connections before freezing candidates. The amendment was made before
downloading human outcomes or reviewing any new scores. CATH-unmapped
development portions and more remote matches remain outside the screen.
