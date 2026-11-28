"""Replay paired training-size controls on the fixed structural holdout."""
import argparse
import gzip
import hashlib
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score

from audit_overlap import cohort_inputs
from pocketshift.evaluate import paired_effect
from pocketshift.families import read_json
from pocketshift.labels import get_labels
from pocketshift.model import MODEL_FEATURES, digest, fit_models, load_features
from pocketshift.provenance import write_json

ROOT = Path(__file__).resolve().parents[1]
STRICT = ROOT / "results/strict_holdout"
ORIGINAL = ROOT / "results/study"
WORK = ROOT / "build/size_controls"
FOCUS = ("full", "static_geometry", "full_minus_static")
STATIC = ("static_contacts", "static_geometry")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def frozen_strict():
    lock = read_json(STRICT / "evaluation_lock.json")
    raw = gzip.decompress((STRICT / "cohort.json.gz").read_bytes())
    if sha(raw) != lock["cohort_sha256"]:
        raise ValueError("Strict cohort differs from its published lock")
    return json.loads(raw), lock


def make_plan(config):
    original, original_lock = cohort_inputs(ROOT)
    strict, strict_lock = frozen_strict()
    membership_path = STRICT / "split_membership.json"
    membership = {r["key"]: r for r in read_json(membership_path)}
    domains_path = ROOT / "results/overlap/cath_chain_domains.json"
    lengths = {r["key"]: r["observed_residues"] for r in read_json(domains_path)}
    fixed = {split: sorted(r["key"] for r in strict if r["split"] == split)
             for split in ("train", "validation", "test")}
    rows = {r["key"]: r for r in original}
    retained = set(fixed["train"])
    relatives = {key for key, r in membership.items()
                 if r["source_split"] == "train" and r["disposition"] == "component_reserved_for_test"}
    pool = retained | relatives
    test_groups = {membership[key]["component"] for key in fixed["test"]}
    val_groups = {membership[key]["component"] for key in fixed["validation"]}
    if any(rows[key]["split"] != "train" or membership[key]["component"] in val_groups for key in pool):
        raise ValueError("Ineligible control training chain")
    if relatives != {key for key in pool if membership[key]["component"] in test_groups}:
        raise ValueError("Training pool exposure status is inconsistent")

    small_size = len(retained)
    large_size = config["larger_training_chains"]
    small_budget = Counter(rows[key]["fold"] for key in retained)
    raw_budgets = {fold: count * large_size / small_size for fold, count in small_budget.items()}
    large_budget = {fold: int(count) for fold, count in raw_budgets.items()}
    remainder = large_size - sum(large_budget.values())
    for fold in sorted(large_budget, key=lambda f: (-(raw_budgets[f] % 1), f))[:remainder]:
        large_budget[fold] += 1
    fold_keys = {fold: sorted(key for key in pool if rows[key]["fold"] == fold)
                 for fold in sorted(small_budget)}
    if any(large_budget[f] > len(keys) for f, keys in fold_keys.items()):
        raise ValueError("The matching pool cannot meet the large source-fold budgets")

    rng = np.random.default_rng(config["seed"])
    target_mean = sum(lengths[key] for key in retained) / small_size

    def chain_summary(keys):
        return {
            "train_keys": sorted(keys),
            "training_residues": sum(lengths[key] for key in keys),
            "linked_training_chains": len(set(keys) & relatives),
        }

    def matched_length(keys):
        return abs(sum(lengths[key] for key in keys) / len(keys) / target_mean - 1) <= config[
            "mean_observed_residue_tolerance_fraction"
        ]

    draws = []
    used = set()
    for _ in range(config["maximum_attempts"]):
        order = {fold: rng.permutation(keys).tolist() for fold, keys in fold_keys.items()}
        small = [key for fold, keys in order.items() for key in keys[:small_budget[fold]]]
        large = [key for fold, keys in order.items() for key in keys[:large_budget[fold]]]
        signature = tuple(sorted(small))
        if signature in used or not matched_length(small) or not matched_length(large):
            continue
        if abs(len(set(large) & relatives) / large_size - len(set(small) & relatives) / small_size) > config[
            "linked_fraction_tolerance"
        ]:
            continue
        used.add(signature)
        draws.append({"draw": len(draws) + 1, "small": chain_summary(small), "large": chain_summary(large)})
        if len(draws) == config["replicates"]:
            break
    if len(draws) != config["replicates"]:
        raise ValueError("Unable to make all requested nested controls at the configured tolerances")

    return {
        "config": config,
        "strict_cohort_sha256": strict_lock["cohort_sha256"],
        "strict_scores_sha256": strict_lock["scores_sha256"],
        "original_development_labels_sha256": original_lock["development_labels_sha256"],
        "membership_sha256": digest(membership_path),
        "cath_sha256": digest(domains_path),
        "validation_keys": fixed["validation"], "test_keys": fixed["test"],
        "train_source_fold_budgets": {"small": dict(small_budget), "large": large_budget},
        "linked_train_keys": sorted(relatives),
        "strict": chain_summary(retained), "full_pool": chain_summary(pool),
        "draws": draws,
    }


def prepare_workers(plan, feature_root=ROOT, workspace=WORK):
    global data, labels, study_config, score_workspace
    score_workspace = workspace
    planned = set(plan["full_pool"]["train_keys"] + plan["validation_keys"] + plan["test_keys"])
    data = {row["key"]: (row, features)
            for row, features in load_features(feature_root, {"train", "validation", "test"}) if row["key"] in planned}
    if set(data) != planned:
        raise ValueError("Run the original notebooks to regenerate the frozen apo feature cache")
    path = feature_root / "build/study/development_labels.npz"
    expected = plan.get("development_labels_sha256") or plan["original_development_labels_sha256"]
    if digest(path) != expected:
        raise ValueError("Original development labels do not match their lock")
    with np.load(path) as vectors:
        labels = {key: vectors[key] for key in plan["full_pool"]["train_keys"] + plan["validation_keys"]}
    study_config = read_json(ROOT / "configs/study.json")


def fit_arm(job):
    name, train_keys, validation, test = job
    models, scores, residues = fit_models(
        [data[key] for key in train_keys], [data[key] for key in validation],
        [data[key] for key in test], labels, study_config,
    )
    validation_ap = {model: values["validation_macro_ap"] for model, values in models.items()}
    def serialize(payload):
        return json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")

    archive = serialize(scores)
    path = score_workspace / "frozen_scores" / f"{name}.json.gz"
    path.write_bytes(gzip.compress(archive, compresslevel=3, mtime=0))
    return name, {
        "models_sha256": sha(serialize(models)),
        "test_scores_sha256": sha(archive),
        "validation_static": max(STATIC, key=validation_ap.get),
        "training_residues": residues,
    }


def arm_evaluation(name, lock, test_keys, truth, author_residues, workspace=WORK):
    raw = gzip.decompress((workspace / "frozen_scores" / f"{name}.json.gz").read_bytes())
    if sha(raw) != lock[name]["test_scores_sha256"]:
        raise ValueError(f"Frozen control scores changed: {name}")
    scores = json.loads(raw)
    if set(scores) != set(test_keys):
        raise ValueError(f"Unexpected evaluation cohort in {name}")
    by_chain = {}
    for key in test_keys:
        entry = scores[key]
        if author_residues[key] != entry["author_residues"]:
            raise ValueError(f"Frozen control residue order changed in {name}/{key}")
        by_chain[key] = {
            model: float(average_precision_score(truth[key], entry["scores"][model]))
            for model in MODEL_FEATURES
        }
        by_chain[key]["full_minus_static"] = by_chain[key]["full"] - by_chain[key]["static_geometry"]
    return by_chain


def evaluate_controls(plan, lock):
    strict_root = ROOT / "build/strict/replay"
    ordinary = ROOT / "build/study"
    if not (strict_root / "build/study/cohort.json").exists():
        raise ValueError("Run scripts/rerun_structural_holdout.py before evaluating the controls")
    if digest(strict_root / "build/study/cohort.json") != plan["strict_cohort_sha256"]:
        raise ValueError("Replayed strict cohort does not match the published lock")
    truth, mapping = get_labels(strict_root, {"test"})
    test_keys = plan["test_keys"]
    if set(truth) != set(test_keys) or not all(row["evaluable_for_ap"] for row in mapping.values()):
        raise ValueError("Controls require the 34 evaluable strict test chains")
    strict_cohort, _ = frozen_strict()
    by_key = {row["key"]: row for row in strict_cohort}
    author = {}
    for key in test_keys:
        with np.load(ordinary / f"structural/{by_key[key]['apo']}.npz") as arrays:
            author[key] = arrays["author"].tolist()
    scores = {name: arm_evaluation(name, lock, test_keys, truth, author) for name in lock}
    archived = read_json(STRICT / "per_protein_ap.json")
    for key in test_keys:
        for name, value in archived[key].items():
            if not np.isclose(value, scores["strict"][key][name], rtol=0, atol=1e-12):
                raise ValueError("Strict reference replay does not reproduce published test AP")

    models = (*MODEL_FEATURES, "full_minus_static")
    draws = plan["draws"]
    groups = [by_key[key]["family"] for key in test_keys]
    replicates = read_json(ROOT / "configs/study.json")["bootstrap_replicates"]
    seed = plan["config"]["seed"]

    def vector(arm, metric):
        return np.array([scores[arm][key][metric] for key in test_keys])

    def quantify(values):
        return {"mean": float(values.mean()), "central_95pct_draw_range": np.quantile(values, [.025, .975]).tolist()}

    distributions = {arm: {} for arm in ("small", "large")}
    effects = {metric: {} for metric in FOCUS}
    for metric in models:
        small = np.stack([vector(f"small_{r['draw']:03d}", metric) for r in draws])
        large = np.stack([vector(f"large_{r['draw']:03d}", metric) for r in draws])
        distributions["small"][metric] = quantify(small.mean(axis=1))
        distributions["large"][metric] = quantify(large.mean(axis=1))
        if metric in effects:
            for name, deltas in (
                ("matched_55_minus_strict_55", small - vector("strict", metric)),
                ("nested_72_minus_matched_55", large - small),
            ):
                result = paired_effect(deltas.mean(axis=0), groups, seed, replicates)
                result.pop("sign_flip_p")
                result["central_95pct_draw_range"] = quantify(deltas.mean(axis=1))["central_95pct_draw_range"]
                effects[metric][name] = result
    metrics = {name: {metric: float(vector(name, metric).mean()) for metric in models} for name in scores}
    summary = {
        "test_chains": len(test_keys), "validation_chains": len(plan["validation_keys"]),
        "test_components": len(set(groups)), "repeated_pairs": len(draws),
        "training_chains": {"strict": len(plan["strict"]["train_keys"]),
                            "small": len(draws[0]["small"]["train_keys"]),
                            "large": len(draws[0]["large"]["train_keys"]),
                            "full_pool": len(plan["full_pool"]["train_keys"])},
        "arm_distributions": distributions, "paired_effects": effects,
        "strict": metrics["strict"], "full_pool": metrics["full_pool"],
        "validation_static_counts": dict(Counter(row["validation_static"] for row in lock.values())),
    }
    write_json(WORK / "per_fit_macro_ap.json", metrics)
    write_json(WORK / "per_chain_ap.json", scores)
    write_json(WORK / "summary.json", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    plan = make_plan(read_json(ROOT / "configs/size_matched_controls.json"))
    write_json(WORK / "membership_plan.json", plan)
    print(f"{len(plan['draws'])} nested draws on {len(plan['test_keys'])} fixed tests", flush=True)
    if args.plan_only:
        return
    (WORK / "frozen_scores").mkdir(exist_ok=True)
    arms = {"strict": plan["strict"], "full_pool": plan["full_pool"]}
    for row in plan["draws"]:
        arms.update({f"{arm}_{row['draw']:03d}": row[arm] for arm in ("small", "large")})
    jobs = [(name, arm["train_keys"], plan["validation_keys"], plan["test_keys"]) for name, arm in arms.items()]
    with ProcessPoolExecutor(max_workers=args.jobs, initializer=prepare_workers, initargs=(plan,)) as pool:
        locked = {}
        for index, (name, info) in enumerate(pool.map(fit_arm, jobs), 1):
            if info["training_residues"] != arms[name]["training_residues"]:
                raise ValueError(f"Control feature cache residue count changed in {name}")
            locked[name] = info
            if index % 20 == 0:
                print(f"Froze {index} of {len(jobs)} fits", flush=True)
    write_json(WORK / "prediction_lock.json", {
        "plan_sha256": digest(WORK / "membership_plan.json"),
        "study_config_sha256": digest(ROOT / "configs/study.json"),
        "fit": locked,
    })
    summary = evaluate_controls(plan, locked)
    print(json.dumps(summary["paired_effects"], indent=2))


if __name__ == "__main__":
    main()
