"""Apply the hash-verified 67-chain fit to the screened external human cohort."""
import gzip
import hashlib
import json
import re
from collections import defaultdict

import gemmi
import numpy as np
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.preprocessing import StandardScaler

from prepare_new_cohort import ROOT, SOURCE, WORK, expanded_inputs, source_rows
from pocketshift.evaluate import paired_effect
from pocketshift.families import read_json
from pocketshift.features import prepare_embeddings, prepare_structures
from pocketshift.model import digest, fit_models, load_features
from pocketshift.provenance import write_json
from pocketshift.study_data import download


def canonical(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def hash_bytes(data):
    return hashlib.sha256(data).hexdigest()


def predict(rows, models):
    """Replay the exact scikit-learn transforms recorded in the frozen fit."""
    scores = {row["key"]: {"family": row["family"], "author_residues": x["author"].tolist(),
                           "scores": {}, "calibrated": {}}
              for row, x in rows}

    def logistic(coefficient, intercept):
        estimator = LogisticRegression()
        estimator.coef_ = np.array([coefficient])
        estimator.intercept_ = np.array([intercept])
        estimator.classes_ = np.array([0, 1])
        estimator.n_features_in_ = len(coefficient)
        return estimator

    for name, model in models.items():
        scaler = StandardScaler()
        scaler.mean_ = np.array(model["scaler_mean"])
        scaler.scale_ = np.array(model["scaler_scale"])
        scaler.n_features_in_ = model["feature_count"]
        classifier = logistic(model["coefficient"], model["intercept"])
        calibration = logistic([model["calibration_slope"]], model["calibration_intercept"])
        for row, features in rows:
            matrix = np.column_stack([features[key] for key in model["feature_blocks"]])
            logits = classifier.decision_function(scaler.transform(matrix))
            entry = scores[row["key"]]
            entry["scores"][name] = np.round(expit(logits), 8).tolist()
            entry["calibrated"][name] = np.round(calibration.predict_proba(logits[:, None])[:, 1], 8).tolist()
    return scores


def frozen_models(plan, lock):
    # The 67-chain reference is replayed using only its original development.
    replay = ROOT / "build/expanded/replay"
    src = replay / "build/study"
    if digest(src / "cohort.json") != plan["expanded_cohort_sha256"]:
        raise ValueError("Rebuild the expanded training features before recovering the model")
    if digest(src / "development_labels.npz") != plan["development_labels_sha256"]:
        raise ValueError("Expanded development labels differ from the frozen input")
    data = {row["key"]: (row, values) for row, values in load_features(replay, {"train", "validation", "test"})}
    with np.load(src / "development_labels.npz") as vectors:
        labels = dict(vectors)
    config = read_json(ROOT / "configs/study.json")
    if digest(ROOT / "configs/study.json") != lock["study_config_sha256"]:
        raise ValueError("Study configuration differs from the frozen fit")
    models, _, n = fit_models(
        [data[key] for key in plan["full_pool"]["train_keys"]],
        [data[key] for key in plan["validation_keys"]], [], labels, config,
    )
    expected = lock["fit"]["full_pool"]
    if hash_bytes(canonical(models)) != expected["models_sha256"] or n != expected["training_residues"]:
        raise ValueError("Recovered parameters differ from the archived 67-chain fit")
    old_scores = predict([data[key] for key in plan["test_keys"]], models)
    if hash_bytes(canonical(old_scores)) != expected["test_scores_sha256"]:
        raise ValueError("Recovered inference differs from the archived reference scores")
    return models


def cohort_features(cohort, work=WORK):
    replay = work / "replay"
    output = replay / "build/study"
    output.mkdir(parents=True, exist_ok=True)
    for name in ("configs", "data"):
        path = replay / name
        if not path.exists():
            path.symlink_to(ROOT / name, target_is_directory=True)
        if path.resolve() != ROOT / name:
            raise ValueError(f"Unexpected replay location: {path}")
    write_json(output / "cohort.json", cohort)
    status = prepare_structures(replay)
    if any("observed" not in row for row in status):
        raise ValueError("Frozen external cohort did not reproduce its structural features")
    prepare_embeddings(replay)
    rows = load_features(replay, {"test"})
    if {row["key"] for row, _ in rows} != {row["key"] for row in cohort}:
        raise ValueError("Incomplete external cohort feature matrix")
    return rows


def integer_id(value):
    match = re.fullmatch(r"(-?\d+)[A-Za-z]?", value)
    return int(match[1]) if match else None


def source_alpha_atoms(path, chain):
    residues = defaultdict(lambda: defaultdict(set))
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[12:16].strip() == "CA" and line[21] == chain:
            author = line[22:27].strip()
            code = gemmi.find_tabulated_residue(line[17:20].strip()).one_letter_code.upper()
            number = integer_id(author)
            if number is not None and code in "ACDEFGHIKLMNPQRSTVWY":
                residues[number][author].add(code)
    result = {}
    for number, authors in residues.items():
        if len(authors) == 1:
            codes = next(iter(authors.values()))
            if len(codes) == 1:
                result[number] = next(iter(codes))
    return result


def map_labels(row, score, feature, source):
    folder = WORK / "source_outcomes"
    label_path = folder / f"{row['apo']}_labels.json"
    receptor_path = folder / f"{row['apo']}_source.pdb"
    label_sha = download(SOURCE + source["label_path"], label_path, source["label_sha256"])
    receptor_sha = download(SOURCE + source["receptor_path"], receptor_path, source["receptor_sha256"])
    record = read_json(label_path)
    if record["pdb_id"].upper() != row["apo"] or record["chain"] != row["chain"] or (
        record.get("uniprot") is not None and record["uniprot"] not in row["uniprot"]
    ):
        raise ValueError(f"External label identity mismatch: {row['key']}")
    positive = set(record["cryptic_residues"])
    receptor = source_alpha_atoms(receptor_path, row["chain"])
    if not receptor or not positive <= receptor.keys():
        raise ValueError(f"Source positive residues do not map to the source receptor: {row['key']}")
    trajectory = score["author_residues"]
    indices = defaultdict(list)
    for index, author in enumerate(trajectory):
        number = integer_id(author)
        if number is not None:
            indices[number].append(index)
    usable = []
    numbers = []
    mismatches = 0
    for number, positions in indices.items():
        if len(positions) != 1 or number not in receptor:
            continue
        index = positions[0]
        sequence_index = int(feature["seq"][index])
        if row["sequence"][sequence_index] != receptor[number]:
            mismatches += 1
            continue
        usable.append(index)
        numbers.append(number)
    truth = np.array([number in positive for number in numbers], dtype=int)
    if len(truth) < 2 or len(set(truth)) != 2:
        raise ValueError(f"Cohort chain has no evaluable comparison after exact mapping: {row['key']}")
    return np.array(usable), truth, {
        "source": row["source"], "author_chain": row["chain"], "observed_apo_residues": len(trajectory),
        "source_receptor_residues": len(receptor), "source_positive_residues": len(positive),
        "evaluated_residues": len(truth), "evaluated_positive_residues": int(truth.sum()),
        "identity_mismatches": mismatches, "label_sha256": label_sha, "receptor_sha256": receptor_sha,
        "evaluation_author_numbers": numbers, "evaluation_labels": truth.tolist(),
    }


def evaluate(rows, predictions, lock, *, work=WORK, sources=None, mapper=map_labels,
             source_groups=("set_a", "sets_bc")):
    name_to_score = {}
    mappings = {}
    if sources is None:
        sources = source_rows()
    for row, feature in rows:
        key = row["key"]
        positions, truth, mapping = mapper(row, predictions[key], feature, sources[key])
        mappings[key] = mapping
        if positions is None:
            continue
        name_to_score[key] = {}
        for name, p in predictions[key]["scores"].items():
            raw = np.asarray(p)[positions]
            calibrated = np.asarray(predictions[key]["calibrated"][name])[positions]
            name_to_score[key][name] = {
                "average_precision": float(average_precision_score(truth, raw)),
                "brier_raw": float(np.mean((raw - truth) ** 2)),
                "brier_calibrated": float(np.mean((calibrated - truth) ** 2)),
            }

    by_source = {}
    for source in source_groups:
        members = sorted(key for key in name_to_score if mappings[key]["source"] == source)
        if not members:
            by_source[source] = {"evaluable_chains": 0}
            continue
        groups = [predictions[key]["family"] for key in members]
        models = {}
        weights = [mappings[key]["evaluated_residues"] for key in members]
        for model in predictions[members[0]]["scores"]:
            scores = [name_to_score[key][model] for key in members]
            models[model] = {"average_precision": float(np.mean([item["average_precision"] for item in scores]))}
            for metric in ("brier_raw", "brier_calibrated"):
                models[model][metric] = float(np.average([item[metric] for item in scores], weights=weights))
        config = read_json(ROOT / "configs/study.json")
        delta = [
            name_to_score[key]["full"]["average_precision"] - name_to_score[key]["static_geometry"]["average_precision"]
            for key in members
        ]
        effect = paired_effect(delta, groups, config["seed"], config["bootstrap_replicates"])
        effect.pop("sign_flip_p")
        by_source[source] = {
            "evaluable_chains": len(members), "components": len(set(groups)),
            "evaluated_residues": sum(mappings[k]["evaluated_residues"] for k in members),
            "positive_residues": sum(mappings[k]["evaluated_positive_residues"] for k in members),
            "constant_score_macro_ap": float(np.mean([mappings[k]["evaluated_positive_residues"] /
                                                      mappings[k]["evaluated_residues"] for k in members])),
            "models": models, "full_minus_static": effect,
        }
    result = {"sources": by_source, "evaluation_lock": lock}
    write_json(work / "label_mapping.json", mappings)
    write_json(work / "per_protein_metrics.json", name_to_score)
    write_json(work / "heldout_metrics.json", result)
    print(json.dumps(result, indent=2), flush=True)


def main():
    _, _, plan, old_lock = expanded_inputs()
    cohort_path = WORK / "cohort.json"
    screen_path = WORK / "screening_summary.json"
    cohort = read_json(cohort_path)
    summary = read_json(screen_path)
    if not cohort or sorted(row["key"] for row in cohort) != summary["retained_keys"] or summary["cross_links_in_retained"]:
        raise ValueError("The external cohort must pass the direct domain screen before scoring")
    models = frozen_models(plan, old_lock)
    rows = cohort_features(cohort)
    predictions = predict(rows, models)
    model_bytes = canonical(models)
    score_bytes = canonical(predictions)
    lock = {
        "cohort_sha256": digest(cohort_path), "screen_sha256": digest(screen_path),
        "frozen_models_sha256": hash_bytes(model_bytes), "predictions_sha256": hash_bytes(score_bytes),
        "matches_archived_reference_parameters_and_scores": True,
    }
    (WORK / "frozen_models.json.gz").write_bytes(gzip.compress(model_bytes, mtime=0))
    (WORK / "predictions.json.gz").write_bytes(gzip.compress(score_bytes, mtime=0))
    write_json(WORK / "evaluation_lock.json", lock)
    print("Locked new apo-only scores", lock, flush=True)
    evaluate(rows, predictions, lock)


if __name__ == "__main__":
    main()
