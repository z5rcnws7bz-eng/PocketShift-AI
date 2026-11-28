# Repeated training-size controls

All fits use the same 34 test chains and 21 validation chains from the
strict structural holdout. The 55-chain controls match original source-fold
counts exactly and mean observed Cα counts within 5%. Each control has a
nested 72-chain extension with approximately proportional fold counts and
a test-linked training fraction within three percentage points. The mixed
training pool allows relatives of test chains. These scores diagnose split
sensitivity on a fixed test sample.

| Training arm | Full-fusion macro AP | Static-geometry macro AP | Fusion gain |
| --- | ---: | ---: | ---: |
| Filtered, 55 | 0.245 | 0.239 | 0.006 |
| Matched controls, 55 | 0.296 | 0.234 | 0.062 |
| Nested controls, 72 | 0.309 | 0.234 | 0.075 |
| Full eligible pool, 88 | 0.318 | 0.234 | 0.084 |

The 55- and 72-chain rows average 64 paired draws. On the same 34 test
chains, the fixed-size full-fusion shift was **+0.051 AP** (95% test-component
bootstrap interval **−0.034 to +0.153**). Adding 17 chains within the mixed
pool gave **+0.013 AP** (interval **+0.007 to +0.018**). For the full-minus-static
gap, the corresponding changes were **+0.056 AP** (−0.024 to +0.149) and
**+0.013 AP** (+0.008 to +0.017).

The matched controls included 17–22 test-linked training chains at size 55
and 22–28 at size 72. The 55-chain draws averaged 13,967 observed training
residues versus 14,031 for the filtered reference. The fraction of test-linked
chains was matched across nested sizes, so the larger samples could still
contain additional test relatives in absolute terms. Both comparisons remain
conditional on the available cohort. The fixed-size interval includes zero,
and the two shifts do not provide a causal decomposition.

## Artifacts and reproduction

- [Membership for all paired draws](membership_plan.json)
- [Per-model results by fit](per_fit_macro_ap.json)
- [Per-protein AP by fit](per_chain_ap.json.gz)
- [Summary and paired intervals](summary.json)
- [Fit and prediction digests](prediction_lock.json)
- [Experiment specification](../../protocols/size_matched_controls.md)
- [Manuscript comparison figure](../../manuscript/figures/size_matched_controls.png)

The script stages score vectors under `build/size_controls/` and
writes their digests before loading test outcomes. Evaluation checks each
score archive against its digest. The archived results preserve all per-chain and per-fit AP values.
The intervals resample test components conditional on the realized training
draws. Central draw ranges in the summary quantify variability across
training draws.

```sh
make setup-study
make notebooks
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python scripts/rerun_structural_holdout.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python scripts/run_size_matched_controls.py
```
