"""Fit development-only models and freeze apo-only held-out scores."""
import hashlib
from pathlib import Path

import numpy as np
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.preprocessing import StandardScaler

from pocketshift.families import read_json
from pocketshift.features import embedding_file
from pocketshift.provenance import write_json

MODEL_FEATURES = {
    "onehot": ("onehot",),
    "esm": ("esm",),
    "static_contacts": ("contacts",),
    "static_geometry": ("static",),
    "gnm": ("gnm",),
    "esm_static": ("esm", "static"),
    "static_gnm": ("static", "gnm"),
    "full": ("esm", "static", "gnm"),
}


def digest(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load_features(root, splits):
    output = root / "build/study"
    revision = read_json(root / "configs/study.json")["esm_revision"]
    included = {row["key"] for row in read_json(output / "structure_status.json") if "observed" in row}
    data = []
    for item in read_json(output / "cohort.json"):
        if item["split"] not in splits or item["key"] not in included:
            continue
        with np.load(output / f"structural/{item['apo']}.npz") as arrays:
            values = dict(arrays)
        values["contacts"] = values["static"][:, :5]
        embedding = np.load(embedding_file(output, item, revision))
        values["esm"] = embedding[values["seq"]]
        data.append((item, values))
    return data


def macro_ap(labels, scores):
    terms = [
        average_precision_score(truth, prediction)
        for truth, prediction in zip(labels, scores, strict=True)
        if np.unique(truth).size == 2
    ]
    return float(np.mean(terms)) if terms else None


def fit_models(train, validation, test, labels, config, *, baselines_only=False):
    """Fit the fixed model specifications and score apo-only feature blocks."""
    train_y = np.concatenate([labels[row["key"]] for row, _ in train])
    val_y = [labels[row["key"]] for row, _ in validation]
    models = {}
    predictions = {item["key"]: {
        "family": item["family"], "author_residues": values["author"].tolist(),
        "scores": {}, "calibrated": {},
    } for item, values in test}

    for name, blocks in MODEL_FEATURES.items():
        if baselines_only and len(blocks) > 1:
            continue

        def matrix(values):
            return np.column_stack([values[block] for block in blocks])
        train_x = np.concatenate([matrix(values) for _, values in train])
        scaler = StandardScaler().fit(train_x)
        classifier = LogisticRegression(C=config["regularization_c"], max_iter=1500,
                                        random_state=config["seed"])
        classifier.fit(scaler.transform(train_x), train_y)
        if int(classifier.n_iter_[0]) == classifier.max_iter:
            raise ValueError(f"Model {name} did not converge")

        def logits(values):
            return classifier.decision_function(scaler.transform(matrix(values)))

        validation_logits = [logits(values) for _, values in validation]
        calibration = LogisticRegression(C=1.0, max_iter=1000, random_state=config["seed"])
        calibration.fit(np.concatenate(validation_logits).reshape(-1, 1), np.concatenate(val_y))
        models[name] = {
            "feature_blocks": list(blocks),
            "feature_count": int(train_x.shape[1]),
            "validation_macro_ap": macro_ap(val_y, validation_logits),
            "scaler_mean": scaler.mean_.tolist(), "scaler_scale": scaler.scale_.tolist(),
            "coefficient": classifier.coef_[0].tolist(), "intercept": float(classifier.intercept_[0]),
            "calibration_slope": float(calibration.coef_[0, 0]),
            "calibration_intercept": float(calibration.intercept_[0]),
        }
        for item, values in test:
            p = predictions[item["key"]]
            score = logits(values)
            p["scores"][name] = np.round(expit(score), 8).tolist()
            p["calibrated"][name] = np.round(calibration.predict_proba(score[:, None])[:, 1], 8).tolist()
    return models, predictions, len(train_y)


def fit(root: Path, *, baselines_only: bool = False):
    output = root / "build/study"
    config = read_json(root / "configs/study.json")
    development_labels = output / "development_labels.npz"
    with np.load(development_labels) as arrays:
        labels = dict(arrays)
    train = load_features(root, {"train"})
    validation = load_features(root, {"validation"})
    test = [] if baselines_only else load_features(root, {"test"})
    if set(labels) != {row["key"] for row, _ in (*train, *validation)}:
        raise ValueError("Staged label keys differ from the development feature cohort")
    models, predictions, training_residues = fit_models(
        train, validation, test, labels, config, baselines_only=baselines_only
    )
    frozen = {
        "schema": "pocketshift.study.v1", "seed": config["seed"],
        "study_config_sha256": digest(root / "configs/study.json"),
        "cohort_sha256": digest(output / "cohort.json"),
        "models": models,
    }
    validation_scores = {name: d["validation_macro_ap"] for name, d in frozen["models"].items()}
    if baselines_only:
        write_json(output / "validation_baselines.json", validation_scores)
        return validation_scores
    static = ("static_contacts", "static_geometry")
    frozen["selected_static"] = max(static, key=lambda name: frozen["models"][name]["validation_macro_ap"])
    frozen["training_residues"] = training_residues
    frozen["model_counts"] = {"train": len(train), "validation": len(validation), "test": len(test)}
    write_json(output / "frozen_models.json", frozen)
    write_json(output / "frozen_test_scores.json", predictions)
    lock = {
        "model_sha256": digest(output / "frozen_models.json"),
        "scores_sha256": digest(output / "frozen_test_scores.json"),
        "cohort_sha256": frozen["cohort_sha256"],
        "development_labels_sha256": digest(development_labels),
        "held_out_labels_loaded_in_fit": False,
    }
    write_json(output / "evaluation_lock.json", lock)
    return validation_scores
