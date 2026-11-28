import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path
from statistics import mean

import pytest

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/size_controls"


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def test_paired_control_draws_are_nested_and_match_the_predefined_rules():
    plan = load(OUT / "membership_plan.json")
    config = load(ROOT / "configs/size_matched_controls.json")
    assert config == plan["config"]
    assert len(plan["test_keys"]) == 34
    assert len(plan["validation_keys"]) == 21

    original = gzip.decompress((ROOT / "results/study/cohort.json.gz").read_bytes())
    fold = {row["key"]: row["fold"] for row in json.loads(original)}
    strict = gzip.decompress((ROOT / "results/strict_holdout/cohort.json.gz").read_bytes())
    for role in ("validation", "test"):
        assert plan[f"{role}_keys"] == sorted(row["key"] for row in json.loads(strict) if row["split"] == role)
    fixed = set(plan["test_keys"]) | set(plan["validation_keys"])
    pool = set(plan["full_pool"]["train_keys"])
    related = set(plan["linked_train_keys"])
    assert len(pool) == 88 and len(related) == 33
    assert not (pool & fixed)
    domains = load(ROOT / "results/overlap/cath_chain_domains.json")
    lengths = {r["key"]: r["observed_residues"] for r in domains}
    desired = mean(lengths[key] for key in plan["strict"]["train_keys"])
    small_signatures = set()

    assert len(plan["draws"]) == 64
    for draw in plan["draws"]:
        small = set(draw["small"]["train_keys"])
        large = set(draw["large"]["train_keys"])
        assert len(small) == 55 and len(large) == 72
        assert small < large <= pool
        small_signatures.add(frozenset(small))
        assert abs(len(small & related) / len(small) - len(large & related) / len(large)) <= config[
            "linked_fraction_tolerance"
        ]
        for arm, keys in (("small", small), ("large", large)):
            assert Counter(fold[key] for key in keys) == plan["train_source_fold_budgets"][arm]
            assert abs(mean(lengths[key] for key in keys) / desired - 1) <= config[
                "mean_observed_residue_tolerance_fraction"
            ]
            assert draw[arm]["training_residues"] == sum(lengths[key] for key in keys)
    assert len(small_signatures) == len(plan["draws"])


def test_archived_control_scores_reconstruct_the_summary():
    plan_path = OUT / "membership_plan.json"
    plan = load(plan_path)
    lock = load(OUT / "prediction_lock.json")
    assert hashlib.sha256(plan_path.read_bytes()).hexdigest() == lock["plan_sha256"]
    assert hashlib.sha256((ROOT / "configs/study.json").read_bytes()).hexdigest() == lock["study_config_sha256"]

    summary = load(OUT / "summary.json")
    aggregate = load(OUT / "per_fit_macro_ap.json")
    by_chain = json.loads(gzip.decompress((OUT / "per_chain_ap.json.gz").read_bytes()))
    assert aggregate.keys() == by_chain.keys() == lock["fit"].keys()
    assert len(aggregate) == 130
    for fit, result in by_chain.items():
        assert set(result) == set(plan["test_keys"])
        for model, score in aggregate[fit].items():
            assert mean(values[model] for values in result.values()) == pytest.approx(score)
    published_strict = load(ROOT / "results/strict_holdout/heldout_metrics.json")
    assert aggregate["strict"]["full"] == pytest.approx(published_strict["models"]["full"]["macro_ap"])
    for metric in ("full", "static_geometry", "full_minus_static"):
        small = [aggregate[f"small_{draw:03d}"][metric] for draw in range(1, 65)]
        large = [aggregate[f"large_{draw:03d}"][metric] for draw in range(1, 65)]
        effects = summary["paired_effects"][metric]
        assert effects["matched_55_minus_strict_55"]["difference"] == pytest.approx(
            mean(small) - aggregate["strict"][metric]
        )
        assert effects["nested_72_minus_matched_55"]["difference"] == pytest.approx(
            mean(b - a for a, b in zip(small, large, strict=True))
        )
