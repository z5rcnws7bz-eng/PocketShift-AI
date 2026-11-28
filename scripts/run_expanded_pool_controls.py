"""Fit repeated nested size controls using only structurally screened training."""
import gzip
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from prepare_expanded_pool import ROOT, WORK
from run_size_matched_controls import FOCUS, arm_evaluation, fit_arm, frozen_strict, prepare_workers
from pocketshift.evaluate import paired_effect
from pocketshift.families import read_json
from pocketshift.features import embedding_file, prepare_embeddings, prepare_structures
from pocketshift.labels import audit_development_labels, get_labels
from pocketshift.model import MODEL_FEATURES, digest
from pocketshift.provenance import write_json


def stratum(row):
    return ("added" if row.get("training_chain_projection") else "original") + ":" + row["fold"]


def allocation(counts, target):
    total = sum(counts.values())
    result = {key: count * target // total for key, count in counts.items()}
    order = sorted(counts, key=lambda key: (-(counts[key] * target % total), key))
    for key in order[:target - sum(result.values())]:
        result[key] += 1
    return result


def plan_membership(cohort, status, config, strict):
    test = sorted(row["key"] for row in cohort if row["split"] == "test")
    validation = sorted(row["key"] for row in cohort if row["split"] == "validation")
    reference = sorted(row["key"] for row in strict if row["split"] == "train")
    train = {row["key"]: row for row in cohort if row["split"] == "train"}
    if not set(reference) <= train.keys():
        raise ValueError("Historical 55-chain reference changed after expanded screening")
    members = {}
    for key, row in sorted(train.items()):
        members.setdefault(stratum(row), []).append(key)
    counts = {key: len(values) for key, values in members.items()}
    small = config["small_training_chains"]
    large = len(train) - 3
    if large <= small:
        raise ValueError("Too few structurally screened training chains for distinct nested sizes")
    budgets = {"small": allocation(counts, small), "large": allocation(counts, large)}
    if any(budgets["small"][key] > budgets["large"][key] for key in counts):
        raise ValueError("Largest-remainder controls cannot be nested at these sizes")

    def arm(keys):
        return {
            "train_keys": sorted(keys),
            "training_residues": sum(status[key]["observed"] for key in keys),
            "added_chains": sum(bool(train[key].get("training_chain_projection")) for key in keys),
        }

    source_mean = arm(train)["training_residues"] / len(train)
    seen = {"small": set(), "large": set()}
    rng = np.random.default_rng(config["seed"])
    draws = []
    for _ in range(config["maximum_attempts"]):
        order = {key: rng.permutation(values).tolist() for key, values in members.items()}
        candidate = {
            label: arm([chain for key, keys in order.items() for chain in keys[:budgets[label][key]]])
            for label in budgets
        }
        if any(tuple(info["train_keys"]) in seen[label] or abs(
            info["training_residues"] / len(info["train_keys"]) / source_mean - 1
        ) > config["mean_observed_residue_tolerance_fraction"] for label, info in candidate.items()):
            continue
        for label, info in candidate.items():
            seen[label].add(tuple(info["train_keys"]))
        draws.append({"draw": len(draws) + 1, **candidate})
        if len(draws) == config["replicates"]:
            break
    if len(draws) != config["replicates"]:
        raise ValueError("Could not meet the requested nested sampling design")
    return {
        "config": config, "validation_keys": validation, "test_keys": test,
        "original_filtered": arm(reference), "full_pool": arm(train),
        "stratum_budgets": budgets, "draws": draws,
    }


def prepare_replay(cohort):
    replay = WORK / "replay"
    output = replay / "build/study"
    output.mkdir(parents=True, exist_ok=True)
    for name in ("data", "configs"):
        path = replay / name
        if not path.exists():
            path.symlink_to(ROOT / name, target_is_directory=True)
        if path.resolve() != ROOT / name:
            raise ValueError(f"Unexpected expanded replay link: {path}")
    write_json(output / "cohort.json", cohort)
    status = {row["key"]: row for row in prepare_structures(replay)}
    if set(status) != {row["key"] for row in cohort} or any("observed" not in row for row in status.values()):
        raise ValueError("Expanded structural features do not cover the screened cohort")
    revision = read_json(ROOT / "configs/study.json")["esm_revision"]
    original = ROOT / "build/study"
    for row in cohort:
        source = embedding_file(original, row, revision)
        target = embedding_file(output, row, revision)
        if source.is_file() and not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            target.symlink_to(source)
    prepare_embeddings(replay)
    audit_development_labels(replay)
    return replay, output, status


def evaluate_plan(replay, output, plan, cohort, locked):
    truth, mapping = get_labels(replay, {"test"})
    keys = plan["test_keys"]
    if set(truth) != set(keys) or not all(row["evaluable_for_ap"] for row in mapping.values()):
        raise ValueError("Expanded controls require the same 34 evaluable test chains")
    rows = {row["key"]: row for row in cohort}
    authors = {}
    for key in keys:
        with np.load(output / f"structural/{rows[key]['apo']}.npz") as vec:
            authors[key] = vec["author"].tolist()
    by_chain = {name: arm_evaluation(name, locked, keys, truth, authors, WORK) for name in locked}
    old = read_json(ROOT / "results/strict_holdout/per_protein_ap.json")
    for key in keys:
        for model, value in old[key].items():
            if not np.isclose(value, by_chain["original_filtered"][key][model], rtol=0, atol=1e-12):
                raise ValueError("Refitted historical control does not reproduce its archived per-chain AP")

    def vector(name, model):
        return np.array([by_chain[name][key][model] for key in keys])

    def interval(values):
        return np.quantile(values, [.025, .975]).tolist()

    distributions = {"small": {}, "large": {}}
    effects = {}
    groups = [rows[key]["family"] for key in keys]
    seed = plan["config"]["seed"]
    replicates = read_json(ROOT / "configs/study.json")["bootstrap_replicates"]
    models = (*MODEL_FEATURES, "full_minus_static")
    for model in models:
        small = np.stack([vector(f"small_{r['draw']:03d}", model) for r in plan["draws"]])
        large = np.stack([vector(f"large_{r['draw']:03d}", model) for r in plan["draws"]])
        for label, array in (("small", small), ("large", large)):
            draws = array.mean(axis=1)
            distributions[label][model] = {"mean": float(draws.mean()), "central_95pct_draw_range": interval(draws)}
        if model in FOCUS:
            effects[model] = {}
            for label, delta in (
                ("expanded_55_minus_original_55", small - vector("original_filtered", model)),
                ("nested_64_minus_expanded_55", large - small),
            ):
                contrast = paired_effect(delta.mean(axis=0), groups, seed, replicates)
                contrast.pop("sign_flip_p")
                contrast["central_95pct_draw_range"] = interval(delta.mean(axis=1))
                effects[model][label] = contrast
    means = {name: {model: float(vector(name, model).mean()) for model in models} for name in by_chain}
    size = {label: len(plan["draws"][0][label]["train_keys"]) for label in ("small", "large")}
    size.update({label: len(plan[label]["train_keys"]) for label in ("original_filtered", "full_pool")})
    result = {
        "test_chains": len(keys), "validation_chains": len(plan["validation_keys"]),
        "test_components": len(set(groups)), "repeated_pairs": len(plan["draws"]),
        "training_chains": size, "arm_distributions": distributions, "paired_effects": effects,
        "original_filtered": means["original_filtered"], "full_pool": means["full_pool"],
        "validation_static_counts": dict(Counter(row["validation_static"] for row in locked.values())),
    }
    write_json(WORK / "summary.json", result)
    write_json(WORK / "per_fit_macro_ap.json", means)
    write_json(WORK / "per_chain_ap.json", by_chain)
    return result


def main():
    cohort = read_json(WORK / "cohort.json")
    prior, prior_lock = frozen_strict()
    replay, output, status = prepare_replay(cohort)
    plan = plan_membership(cohort, status, read_json(ROOT / "configs/expanded_pool_controls.json"), prior)
    plan.update({
        "development_labels_sha256": digest(output / "development_labels.npz"),
        "expanded_cohort_sha256": digest(output / "cohort.json"),
        "screening_summary_sha256": digest(WORK / "screening_summary.json"),
        "previous_strict_cohort_sha256": prior_lock["cohort_sha256"],
    })
    write_json(WORK / "membership_plan.json", plan)
    print(f"{len(plan['draws'])} paired draws from {len(plan['full_pool']['train_keys'])} screened training chains", flush=True)
    (WORK / "frozen_scores").mkdir(exist_ok=True)
    arms = {name: plan[name] for name in ("original_filtered", "full_pool")}
    for draw in plan["draws"]:
        arms.update({f"{name}_{draw['draw']:03d}": draw[name] for name in ("small", "large")})
    jobs = [(name, arm["train_keys"], plan["validation_keys"], plan["test_keys"]) for name, arm in arms.items()]
    with ProcessPoolExecutor(max_workers=4, initializer=prepare_workers, initargs=(plan, replay, WORK)) as pool:
        locked = {}
        for i, (name, info) in enumerate(pool.map(fit_arm, jobs), 1):
            if info["training_residues"] != arms[name]["training_residues"]:
                raise ValueError(f"Expanded training residue budget changed for {name}")
            locked[name] = info
            if i % 20 == 0:
                print(f"Froze {i} of {len(jobs)} fits", flush=True)
    write_json(WORK / "prediction_lock.json", {
        "plan_sha256": digest(WORK / "membership_plan.json"),
        "study_config_sha256": digest(ROOT / "configs/study.json"),
        "fit": locked,
    })
    result = evaluate_plan(replay, output, plan, cohort, locked)
    print(json.dumps(result["paired_effects"], indent=2))


if __name__ == "__main__":
    main()
