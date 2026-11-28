# Expanded external human evaluation

Twenty additional human chains from 20 structural components were
evaluable with the frozen 67-chain fit. Together with the earlier ACF
evaluation, the external evidence spans 29 chains and 24 detected
structural components. Each source retains its own endpoint.
[Protocol](../../protocols/expanded_external_human.md) ·
[Earlier ACF results](../new_cohort/README.md)

| Source | Evaluable chains and components | Matched residues | Positives | Full fusion AP | Static geometry AP | Paired difference (95% component interval) |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| CryptoBank | 12 | 2,645 | 163 | 0.181 | 0.175 | +0.007 (−0.057 to +0.068) |
| D3PM | 8 | 1,529 | 124 | 0.275 | 0.277 | −0.002 (−0.055 to +0.054) |

Both intervals span zero. Both sources use the same residue-labeling rule:
5 Å holo ligand heavy-atom contacts projected onto identical observed
apo–holo positions, with the two source strata kept separate because
their pair-selection rules differ. AP is averaged per chain.
[All model metrics](heldout_metrics.json) ·
[Per-chain metrics](per_protein_metrics.json) ·
[Figure](../../manuscript/figures/expanded_external_human.png)

## Screening and provenance

Of 89 metadata-eligible chains, 26 had no detected direct or transitive
links to training, validation, or the earlier external cohort. One
representative from each of their 25 structural components was locked
before inference. The retained representatives yielded 2,200 direct
whole-chain and 3,225 mapped domain comparisons with development,
along with 225 whole-chain comparisons with the earlier external chains.
The audit uses US-align TM-scores at a 0.50 cutoff, shared sequence
and accession checks, and CATH superfamily assignments where available.
Remote similarities, unmapped domains, and ESM-2 pretraining membership
remain unresolved.

The recovered model and original 34-chain predictions matched their
archived hashes. Predictions for the 25 external representatives were
locked before residue outcomes were mapped. Five representatives failed
outcome mapping. One CryptoBank chain had inadequate apo contact
coverage. Two D3PM construct alignments were unresolved, one chain had
ambiguous holo ligand copies, and one had inadequate apo contact
coverage.

[Candidate and source manifest](candidate_manifest.json) ·
[Screening summary](screening_summary.json) ·
[Membership](screening_membership.json) ·
[Whole-chain alignments](new_structural_pairs.csv.gz) ·
[Domain alignments](domain_alignments.csv.gz) ·
[Prediction lock](evaluation_lock.json) ·
[Predictions](predictions.json.gz) ·
[Residue mapping](label_mapping.json)

## Reproduction

Use the [expanded-pool setup](../expanded_controls/README.md) to rebuild
the frozen model dependencies. The archived manifest and alignment
tables can then be replayed from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/screen_expanded_external_human.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python scripts/evaluate_expanded_external_human.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/render_manuscript_figures.py
make test
```

Use `--usalign` with the [pinned binary](../overlap/README.md) to
recompute the structural comparisons. The release adapter can regenerate
the prospective manifest from the pinned [CryptoBank release](https://zenodo.org/records/19099155),
[D3PM table](https://www.d3pharma.com/D3PM/pocket_apo_com.php), and human
accession snapshot matching the digest in the manifest. This optional step
requires pandas and ample memory for the original CryptoBank archive.
