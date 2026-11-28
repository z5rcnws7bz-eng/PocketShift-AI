import csv
import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def load(relative):
    return json.loads((ROOT / relative).read_text(encoding="utf-8"))


def test_audit_covers_frozen_cohort_and_reproduces_overlap_counts():
    overlap = ROOT / "results/overlap"
    summary = load("results/overlap/overlap_summary.json")
    lock = load("results/study/evaluation_lock.json")
    assert summary["frozen_cohort_sha256"] == lock["cohort_sha256"]
    assert summary["frozen_predictions_sha256"] == lock["scores_sha256"]

    cath = load("results/overlap/cath_chain_domains.json")
    test = {r["key"]: r["superfamilies"].keys() for r in cath if r["split"] == "test"}
    development = {r["key"]: r["superfamilies"].keys() for r in cath if r["split"] != "test"}
    with gzip.open(overlap / "structural_pairs.csv.gz", "rt", encoding="ascii") as source:
        pairs = list(csv.DictReader(source))
    assert len(pairs) == 10105
    assert {(r["test"], r["development"]) for r in pairs} == {
        (heldout, other) for heldout in test for other in development
    }
    structural = {
        r["test"] for r in pairs if min(float(r["tm_test"]), float(r["tm_development"])) >= 0.50
    }
    homologous = {
        key for key, codes in test.items() if any(codes & other for other in development.values())
    }
    assert len(structural) == summary["structural_comparison"]["heldout_with_high_similarity"] == 22
    assert len(homologous) == summary["cath"]["heldout_sharing_superfamily"] == 19
    assert len(structural | homologous) == summary["cath"]["heldout_with_either_flag"] == 26
    assert len(structural & homologous) == summary["cath"]["heldout_with_both_flags"] == 15

    records = load("results/overlap/unisave_history.json")
    assert {row["key"] for row in records} == set(test)
    assert sum(row["exact_full_match"] for row in records) == 2
    assert sum(row["exact_contiguous_subsequence"] for row in records) == 11
    assert sum(
        row["aligned_identity"] >= 0.95 and row["construct_aligned_coverage"] >= 0.90
        for row in records
    ) == 46
    assert summary["historical_pretraining_proxy"]["actual_checkpoint_training_membership_verified"] is False
