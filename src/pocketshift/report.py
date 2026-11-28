"""Render held-out results and build reproducibility summaries."""
import gzip
from collections import Counter
from importlib.metadata import version
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pocketshift.model import digest
from pocketshift.families import read_json
from pocketshift.provenance import write_json

DISPLAY = {
    "onehot": "Residue identity", "esm": "ESM-2", "static_contacts": "Contact counts",
    "static_geometry": "Static geometry", "gnm": "Gaussian network",
    "esm_static": "ESM-2 + static", "static_gnm": "Static + network", "full": "Full fusion",
}


def data_overview(root):
    output = root / "build/study"
    status = read_json(output / "structure_status.json")
    labels = read_json(output / "development_label_mapping.json")
    summary = {}
    for split in ("train", "validation", "test"):
        included = [row for row in status if row["split"] == split and "observed" in row]
        observations = [row for row in labels.values() if row["split"] == split]
        summary[split] = {
            "structures": len(included),
            "observed_residues": sum(row["observed"] for row in included),
            "mean_structure_coverage": float(np.mean([row["observed"] / row["construct"] for row in included])),
            "development_matched_positives": sum(row["matched_positives"] for row in observations) if observations else None,
        }
    write_json(output / "development_eda.json", summary)
    return summary


def feature_audit(root, block):
    output = root / "build/study"
    rows = [row for row in read_json(output / "structure_status.json") if "observed" in row]
    widths = Counter()
    for row in rows:
        pdb = row["key"].split(":")[0]
        with np.load(output / f"structural/{pdb}.npz") as arrays:
            values = arrays[block]
        if len(values) != row["observed"] or not np.isfinite(values).all():
            raise ValueError(f"Invalid {block} feature rows for {row['key']}")
        widths[values.shape[1]] += 1
    if len(widths) != 1:
        raise ValueError(f"Inconsistent {block} feature widths")
    result = {"feature_block": block, "columns": next(iter(widths)), "chains": len(rows)}
    write_json(output / f"{block}_feature_audit.json", result)
    return result


def make_figures(root):
    output = root / "build/study"
    report = read_json(output / "heldout_metrics.json")
    models = report["models"]
    names = list(DISPLAY)
    values = [models[name]["macro_ap"] for name in names]
    fig, ax = plt.subplots(figsize=(6.4, 4.2), layout="constrained")
    colors = ["#165a72" if name == "full" else "#a0b9c1" for name in names]
    y = np.arange(len(names))
    ax.barh(y, values, color=colors)
    ax.set_yticks(y, [DISPLAY[name] for name in names])
    ax.invert_yaxis()
    ax.axvline(report["constant_score_macro_ap"], color="#9c591e", linestyle="--",
               label="Constant-score reference")
    ax.set(xlim=(0, min(1, max(values) + 0.12)), xlabel="Macro per-protein average precision")
    ax.set_title("Held-out performance on human CryptoBench proteins", loc="left", fontsize=11, weight="bold")
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    for i, value in enumerate(values):
        ax.text(value + 0.007, i, f"{value:.3f}", va="center", fontsize=8)
    fig.savefig(output / "heldout_average_precision.png", dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.3, 4.6), layout="constrained")
    ax.plot([0, 1], [0, 1], color="#687878", linestyle="--", label="Perfect calibration")
    for name, color in (("full", "#165a72"), (report["selected_static_baseline"], "#9c591e")):
        rows = models[name]["reliability_calibrated"]
        for row in rows:
            ax.scatter(row["mean_prediction"], row["positive_fraction"],
                       s=10 + 3 * np.sqrt(row["residues"]), color=color, alpha=0.55)
        ax.plot([row["mean_prediction"] for row in rows], [row["positive_fraction"] for row in rows],
                color=color, linewidth=1, label=DISPLAY[name])
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Mean predicted probability", ylabel="Observed positive fraction")
    ax.set_title("Held-out residue calibration", loc="left", fontsize=11, weight="bold")
    ax.text(0.02, 0.96, "Marker size reflects bin count", transform=ax.transAxes, va="top", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.01, 0.9))
    fig.savefig(output / "heldout_calibration.png", dpi=200)
    plt.close(fig)
    return ("heldout_average_precision.png", "heldout_calibration.png")


def audit_run(root):
    output = root / "build/study"
    cohort = read_json(output / "cohort.json")
    groups = {}
    for item in cohort:
        earlier = groups.setdefault(item["family"], item["split"])
        if earlier != item["split"]:
            raise ValueError("Family group crosses partitions")
    lock = read_json(output / "evaluation_lock.json")
    required = {
        "cohort.json": "cohort_sha256", "frozen_models.json": "model_sha256",
        "frozen_test_scores.json": "scores_sha256",
        "development_labels.npz": "development_labels_sha256",
    }
    for filename, key in required.items():
        if digest(output / filename) != lock[key]:
            raise ValueError(f"Artifact altered after holdout freeze: {filename}")
    family_report = read_json(output / "family_audit.json")
    sources = {
        "coordinates": read_json(output / "coordinates.json"),
        "esm": read_json(output / "esm_inputs.json"),
    }
    write_json(output / "study_inputs.json", sources)
    files = (
        "family_audit.json", "cohort_summary.json", "structure_status.json",
        "development_label_mapping.json", "test_label_mapping.json", "heldout_metrics.json",
        "per_protein_ap.json", "heldout_average_precision.png", "heldout_calibration.png",
        "target_context.json", "development_eda.json", "validation_baselines.json",
    )
    artifacts = {name: digest(output / name) for name in files}
    for name in ("frozen_models.json", "frozen_test_scores.json", "cohort.json"):
        with (output / (name + ".gz")).open("wb") as destination:
            with gzip.GzipFile(filename="", fileobj=destination, mode="wb", mtime=0) as handle:
                handle.write((output / name).read_bytes())
    summary = {
        "family_components_crossing_study_partitions": 0,
        "official_family_clusters_crossing_folds": family_report["clusters_crossing_official_folds"],
        "environment": {name: version(name) for name in ("numpy", "scikit-learn", "scipy", "torch", "transformers", "gemmi")},
        "artifact_sha256": artifacts, "heldout_lock": lock,
    }
    write_json(output / "reproducibility_audit.json", summary)
    return summary
