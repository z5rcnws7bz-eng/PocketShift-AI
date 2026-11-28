import csv
import gzip
import hashlib
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import mean

import pytest

from pocketshift.labels import positive_author_ids

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/expanded_controls"


def record(path):
    return json.loads(path.read_text(encoding="utf-8"))


def uncompress(path):
    return gzip.decompress(path.read_bytes())


def test_positive_projection_uses_only_the_selected_training_chain():
    member = {"key": "1ABC:A", "chain": "A", "split": "train", "training_chain_projection": True}
    pair = {"apo_chain": "A-B", "apo_pocket_selection": ["A_123B", "B_456", "A_789"]}
    assert positive_author_ids(member, [pair]) == {"123B", "789"}
    with pytest.raises(ValueError, match="restricted to expanded training"):
        positive_author_ids({**member, "split": "test"}, [pair])
    with pytest.raises(ValueError, match="Unexpected source chain"):
        positive_author_ids({**member, "training_chain_projection": False}, [pair])


def test_expanded_archive_keeps_anchors_and_verifies_cross_partition_screening():
    cohort = {row["key"]: row for row in json.loads(uncompress(OUT / "cohort.json.gz"))}
    strict = json.loads(uncompress(ROOT / "results/strict_holdout/cohort.json.gz"))
    for split in ("validation", "test"):
        assert {r["key"] for r in strict if r["split"] == split} == {
            key for key, row in cohort.items() if row["split"] == split
        }
    summary = record(OUT / "screening_summary.json")
    added = summary["added_train_chains"]
    assert summary["original_train_chains_retained"] == 55
    assert len(added) == 12
    assert len({cohort[k]["apo"] for k in added}) == 12
    assert all(row["taxonomy"] == [9606] for row in cohort.values())
    labels = record(OUT / "projected_labels.json")
    assert all(0 < labels[key]["matched_positives"] < labels[key]["observed"] for key in added)

    domains = {}
    for source in (ROOT / "results/overlap/cath_chain_domains.json", OUT / "additional_cath.json"):
        domains.update({row["key"]: row for row in record(source)})
    scores = {}
    new_pairs = OUT / "additional_structural_pairs.csv.gz"
    assert hashlib.sha256(new_pairs.read_bytes()).hexdigest() == summary["additional_structural_pairs_sha256"]
    for source in (ROOT / "results/strict_holdout/structural_pairs.csv.gz", new_pairs):
        with gzip.open(source, "rt", encoding="ascii") as handle:
            scores.update({(r["chain_a"], r["chain_b"]): min(float(r["tm_a"]), float(r["tm_b"]))
                           for r in csv.DictReader(handle)})
    assert len(scores) == 18721
    across = 0
    for a, b in combinations(sorted(cohort), 2):
        if cohort[a]["split"] != cohort[b]["split"]:
            across += 1
            assert cohort[a]["sequence_family"] != cohort[b]["sequence_family"]
            assert cohort[a]["family"] != cohort[b]["family"]
            assert not domains[a]["superfamilies"].keys() & domains[b]["superfamilies"].keys()
            assert scores[a, b] < 0.5
    assert across == summary["cross_partition_checks"]["pairs_checked"] == 4399


def test_expanded_repeats_use_nested_training_and_fixed_label_provenance():
    plan_path = OUT / "membership_plan.json"
    plan = record(plan_path)
    lock = record(OUT / "prediction_lock.json")
    assert hashlib.sha256(plan_path.read_bytes()).hexdigest() == lock["plan_sha256"]
    expanded_bytes = uncompress(OUT / "cohort.json.gz")
    assert hashlib.sha256(expanded_bytes).hexdigest() == plan["expanded_cohort_sha256"]
    rows = {row["key"]: row for row in json.loads(expanded_bytes)}
    stratum = {key: ("added" if r.get("training_chain_projection") else "original") + ":" + r["fold"]
               for key, r in rows.items()}
    pool = {key for key, r in rows.items() if r["split"] == "train"}
    assert len(pool) == 67
    assert len(plan["test_keys"]) == 34 and len(plan["validation_keys"]) == 21
    assert len(plan["draws"]) == 64
    reference_mean = plan["full_pool"]["training_residues"] / len(pool)
    for arm, size in (("small", 55), ("large", 64)):
        assert len({tuple(r[arm]["train_keys"]) for r in plan["draws"]}) == 64
        for draw in plan["draws"]:
            sample = draw[arm]
            assert len(set(sample["train_keys"])) == size
            assert Counter(stratum[key] for key in sample["train_keys"]) == plan["stratum_budgets"][arm]
            assert abs(sample["training_residues"] / size / reference_mean - 1) <= 0.05
    assert all(set(r["small"]["train_keys"]) < set(r["large"]["train_keys"]) <= pool for r in plan["draws"])
    fits = record(OUT / "per_fit_macro_ap.json")
    by_chain = json.loads(uncompress(OUT / "per_chain_ap.json.gz"))
    assert len(by_chain) == 130 and by_chain.keys() == fits.keys() == lock["fit"].keys()
    for name, values in by_chain.items():
        assert set(values) == set(plan["test_keys"])
        assert mean(v["full"] for v in values.values()) == pytest.approx(fits[name]["full"])
    summary = record(OUT / "summary.json")
    gain = summary["paired_effects"]["full"]["nested_64_minus_expanded_55"]
    assert gain["difference"] == pytest.approx(mean(
        fits[f"large_{i:03d}"]["full"] - fits[f"small_{i:03d}"]["full"] for i in range(1, 65)
    ))
