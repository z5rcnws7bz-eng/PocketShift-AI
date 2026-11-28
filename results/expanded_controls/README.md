# Expanded structurally screened training pool

The training pool grew from 55 to 67 human apo chains. The analysis kept
the same 21 validation and 34 test chains. We screened 54 candidate chains
across 27 additional development entries. Sixteen representative chains
passed CATH coverage and label checks. Twelve remained after adding 2,968
structural alignments and screening connected components. Across 4,399
retained cross-partition pairs, there were zero shared sequence components,
mapped CATH superfamilies, or US-align pairs reaching the two-normalization
TM-score threshold of 0.50.

The added entries have multi-chain annotations and contribute a single
human chain each. Positive residue annotations were projected onto that
chain. The same per-chain feature pipeline and evaluation labels were used.

| Training arm | Full-fusion macro AP | Static-geometry macro AP | Fusion gain |
| --- | ---: | ---: | ---: |
| Original filtered, 55 chains | 0.2450 | 0.2393 | 0.0057 |
| Expanded pool, 55-chain samples | 0.2358 | 0.2368 | −0.0010 |
| Expanded pool, nested 64-chain samples | 0.2426 | 0.2362 | 0.0064 |
| Expanded pool, all 67 chains | 0.2446 | 0.2365 | 0.0080 |

The 55- and 64-chain rows average 64 nested pairs. The paired increase in
full-fusion AP was **0.0068** (95% test-component bootstrap interval
**0.0030 to 0.0118**). The 95% range across individual paired draws was
**−0.0042 to 0.0170**. Relative to the original filtered 55-chain fit,
the expanded-pool 55-chain samples averaged **−0.0092 AP** (component
interval **−0.0170 to −0.0019**). The full 67-chain fit was within
0.0005 AP of the original filtered reference.

Each 55-chain draw contained nine newly eligible entries, and each
64-chain extension contained twelve. The source-fold and entry-source
mixes were approximately proportional to the expanded pool. The
size contrast is conditional on that composition and the reused test
chains. Residual structural similarity below the cutoffs and exposure
in ESM-2 pretraining remain possible.

## Artifacts

- [Screening summary](screening_summary.json), [candidate dispositions](screening_membership.json), and [expanded cohort](cohort.json.gz)
- [Additional structural pairs](additional_structural_pairs.csv.gz), [coordinate input hashes](additional_coordinates.json), [CATH evidence](additional_cath.json), and [projected training labels](projected_labels.json)
- [Membership for all repeated pairs](membership_plan.json), [per-fit AP](per_fit_macro_ap.json), [per-chain AP](per_chain_ap.json.gz), and [fit digests](prediction_lock.json)
- [Paired intervals](summary.json), [experiment specification](../../protocols/expanded_structural_pool.md), and [manuscript figure](../../manuscript/figures/expanded_pool_controls.png)

## Reproduce

Run from the repository root using the archived US-align evidence.
The preparation script acquires and verifies the additional RCSB coordinate
files. To recompute new alignments, pass `--usalign` with the
[pinned binary](../overlap/README.md).

```sh
make setup-study
make notebooks
OPENBLAS_NUM_THREADS=1 .venv/bin/python scripts/prepare_expanded_pool.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python scripts/run_expanded_pool_controls.py
```
