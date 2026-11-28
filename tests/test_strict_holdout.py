import csv
import gzip
import hashlib
import json
from itertools import combinations
from pathlib import Path

import pytest

from pocketshift.strict_holdout import stricter_cohort

ROOT = Path(__file__).resolve().parents[1]


def test_structural_components_are_built_before_lower_priority_members_are_dropped():
    roles = {"A": "test", "B": "validation", "C": "train", "D": "validation",
             "E": "train", "F": "train"}
    cohort = [{"key": key, "family": key, "split": role} for key, role in roles.items()]
    domains = {
        key: {"observed_residues": 100, "classified_observed_residues": 100,
              "superfamilies": {("shared" if key in ("B", "C") else key): 100}}
        for key in roles
    }
    domains["F"]["classified_observed_residues"] = 69
    scores = {pair: (0.2, 0.2) for pair in combinations("ABCDE", 2)}
    scores["A", "B"] = (0.50, 0.60)
    scores["A", "E"] = (0.48, 0.60)
    rules = {"priority": ["test", "validation", "train"],
             "minimum_cath_coverage_percent": 70, "minimum_bidirectional_tm_score": 0.50}

    selected, dispositions, summary = stricter_cohort(cohort, domains, scores, rules)

    assert [row["key"] for row in selected] == ["A", "D", "E"]
    assert {row["key"]: row["disposition"] for row in dispositions} == {
        "A": "retained", "B": "component_reserved_for_test", "C": "component_reserved_for_test",
        "D": "retained", "E": "retained", "F": "cath_coverage_below_threshold",
    }
    assert summary["cross_partition_checks"] == {
        "pairs_checked": 3, "shared_sequence": 0, "shared_cath": 0, "high_tm": 0,
    }
    scores.pop(("A", "E"))
    with pytest.raises(ValueError, match="all unordered eligible pairs"):
        stricter_cohort(cohort, domains, scores, rules)


def test_archived_structural_rerun_has_disjoint_partitions_and_valid_lock():
    folder = ROOT / "results/strict_holdout"
    lock = json.loads((folder / "evaluation_lock.json").read_text())
    summary = json.loads((folder / "split_summary.json").read_text())
    report = json.loads((folder / "heldout_metrics.json").read_text())
    for artifact, key in (
        ("cohort.json.gz", "cohort_sha256"), ("frozen_models.json.gz", "model_sha256"),
        ("frozen_test_scores.json.gz", "scores_sha256"),
    ):
        content = gzip.decompress((folder / artifact).read_bytes())
        assert hashlib.sha256(content).hexdigest() == lock[key]
    assert report["evaluation_lock"] == lock
    assert hashlib.sha256((folder / "structural_pairs.csv.gz").read_bytes()).hexdigest() == summary["structural_pairs_sha256"]

    cohort = {row["key"]: row for row in json.loads(gzip.decompress((folder / "cohort.json.gz").read_bytes()))}
    domains = {
        row["key"]: row
        for row in json.loads((ROOT / "results/overlap/cath_chain_domains.json").read_text())
    }
    with gzip.open(folder / "structural_pairs.csv.gz", "rt", encoding="ascii") as source:
        scores = {
            (row["chain_a"], row["chain_b"]): min(float(row["tm_a"]), float(row["tm_b"]))
            for row in csv.DictReader(source)
        }
    cross = [(a, b) for a, b in combinations(sorted(cohort), 2) if cohort[a]["split"] != cohort[b]["split"]]
    assert len(cross) == summary["cross_partition_checks"]["pairs_checked"] == 3739
    for key, row in cohort.items():
        assert 100 * domains[key]["classified_observed_residues"] >= 70 * domains[key]["observed_residues"]
        assert row["split"] != "test" or row["fold"] == "test"
    for a, b in cross:
        assert cohort[a]["sequence_family"] != cohort[b]["sequence_family"]
        assert cohort[a]["family"] != cohort[b]["family"]
        assert not domains[a]["superfamilies"].keys() & domains[b]["superfamilies"].keys()
        assert scores[(a, b)] < 0.5
    main = report["primary_full_minus_static"]
    assert main["proteins"] == 34
    assert main["groups"] == 28
    assert main["ci_95"][0] < 0 < main["ci_95"][1]
