"""Evaluate frozen held-out scores and estimate paired family-level uncertainty."""
from collections import defaultdict

import numpy as np
from sklearn.metrics import average_precision_score

from pocketshift.families import read_json
from pocketshift.labels import get_labels
from pocketshift.model import digest
from pocketshift.provenance import write_json

SECONDARY = {
    "adding_gnm_to_esm_static": ("full", "esm_static"),
    "adding_esm_to_static_gnm": ("full", "static_gnm"),
    "adding_geometry_to_esm": ("esm_static", "esm"),
}


def paired_effect(deltas, groups, seed, replicates):
    membership = defaultdict(list)
    for score, family in zip(deltas, groups, strict=True):
        membership[family].append(score)
    if len(membership) < 2:
        return {
            "difference": float(np.mean(deltas)), "ci_95": None,
            "groups": len(membership), "proteins": len(deltas), "sign_flip_p": None,
        }
    sums = np.array([sum(values) for values in membership.values()])
    counts = np.array([len(values) for values in membership.values()])
    rng = np.random.default_rng(seed)
    indices = rng.integers(0, len(sums), size=(replicates, len(sums)))
    bootstrap = sums[indices].sum(axis=1) / counts[indices].sum(axis=1)
    signs = rng.choice([-1, 1], size=(replicates, len(sums)))
    null = np.abs((signs * sums).sum(axis=1) / counts.sum())
    observed = float(np.mean(deltas))
    return {
        "difference": observed,
        "ci_95": np.quantile(bootstrap, [0.025, 0.975]).tolist(),
        "groups": len(sums),
        "proteins": int(counts.sum()),
        "sign_flip_p": float((1 + np.count_nonzero(null >= abs(observed))) / (1 + replicates)),
    }


def reliability(prob, labels):
    rows = []
    membership = np.minimum((prob * 10).astype(int), 9)
    for i in range(10):
        mask = membership == i
        if mask.any():
            rows.append({
                "bin": i, "residues": int(mask.sum()),
                "mean_prediction": float(prob[mask].mean()), "positive_fraction": float(labels[mask].mean()),
            })
    return rows


def evaluate(root, *, partition="Human subset of official test, disjoint from development by defined sequence-family components"):
    output = root / "build/study"
    config = read_json(root / "configs/study.json")
    lock = read_json(output / "evaluation_lock.json")
    model_path = output / "frozen_models.json"
    scores_path = output / "frozen_test_scores.json"
    for path, key in ((model_path, "model_sha256"), (scores_path, "scores_sha256"),
                      (output / "cohort.json", "cohort_sha256"),
                      (output / "development_labels.npz", "development_labels_sha256")):
        if digest(path) != lock[key]:
            raise ValueError(f"{path.name} changed after the holdout lock")
    models = read_json(model_path)
    if digest(root / "configs/study.json") != models["study_config_sha256"]:
        raise ValueError("Study configuration changed after model fitting")

    predictions = read_json(scores_path)
    labels, mapping = get_labels(root, {"test"})
    if set(predictions) != set(labels):
        raise ValueError("Held-out score and label cohorts differ")
    cohort = {row["key"]: row for row in read_json(output / "cohort.json")}
    for key, prediction in predictions.items():
        if cohort[key]["family"] != prediction["family"] or cohort[key]["split"] != "test":
            raise ValueError(f"Incorrect held-out split or family for {key}")
        with np.load(output / f"structural/{cohort[key]['apo']}.npz") as arrays:
            if arrays["author"].tolist() != prediction["author_residues"]:
                raise ValueError(f"Frozen residue IDs differ from label mapping for {key}")
    eligible = [key for key, row in mapping.items() if row["evaluable_for_ap"]]
    if len(eligible) < 2:
        raise ValueError("Too few evaluable held-out structures")
    groups = [predictions[key]["family"] for key in eligible]
    concatenated_labels = np.concatenate(list(labels.values()))
    protein_scores = {}
    metrics = {}
    for name, info in models["models"].items():
        ap = np.array([
            average_precision_score(labels[key], predictions[key]["scores"][name])
            for key in eligible
        ])
        protein_scores[name] = ap
        raw = np.concatenate([predictions[key]["scores"][name] for key in labels])
        calibrated = np.concatenate([predictions[key]["calibrated"][name] for key in labels])
        metrics[name] = {
            "macro_ap": float(ap.mean()),
            "validation_macro_ap": info["validation_macro_ap"],
            "brier_raw": float(np.mean((raw - concatenated_labels) ** 2)),
            "brier_calibrated": float(np.mean((calibrated - concatenated_labels) ** 2)),
            "reliability_calibrated": reliability(calibrated, concatenated_labels),
        }
    prevalence_ap = float(np.mean([np.mean(labels[key]) for key in eligible]))
    static = models["selected_static"]

    def contrast(a, b):
        return paired_effect(protein_scores[a] - protein_scores[b], groups, config["seed"],
                             config["bootstrap_replicates"])

    primary = contrast("full", static)
    primary.pop("sign_flip_p")
    secondary = {key: contrast(a, b) for key, (a, b) in SECONDARY.items()}
    previous = 0
    testable = [key for key, values in secondary.items() if values["sign_flip_p"] is not None]
    for i, key in enumerate(sorted(testable, key=lambda key: secondary[key]["sign_flip_p"])):
        previous = max(previous, min(1, (len(testable) - i) * secondary[key]["sign_flip_p"]))
        secondary[key]["holm_adjusted_p"] = previous
    report = {
        "partition": partition,
        "holdout_scored_structures": len(labels),
        "holdout_ap_evaluable_structures": len(eligible),
        "holdout_residues": len(concatenated_labels),
        "holdout_observed_positive_residues": int(concatenated_labels.sum()),
        "constant_score_macro_ap": prevalence_ap,
        "selected_static_baseline": static,
        "primary_full_minus_static": primary,
        "secondary_ablation_contrasts": secondary,
        "models": metrics,
        "evaluation_lock": lock,
    }
    write_json(output / "heldout_metrics.json", report)
    write_json(output / "test_label_mapping.json", mapping)
    write_json(output / "per_protein_ap.json", {
        key: {name: float(values[i]) for name, values in protein_scores.items()}
        for i, key in enumerate(eligible)
    })
    return report
