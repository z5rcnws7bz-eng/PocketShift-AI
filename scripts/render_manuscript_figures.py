"""Render manuscript figures from frozen PocketShift inputs and outputs."""
import csv
import gzip
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "pocketshift-manuscript"
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
from sklearn.metrics import precision_recall_curve

from pocketshift.families import read_json
from pocketshift.labels import get_labels
from pocketshift.model import digest

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "manuscript/figures"
BLUE = "#116780"
ORANGE = "#A74F19"
TEAL = "#347462"
INK = "#243641"


def save(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=240)
    svg = OUT / f"{name}.svg"
    fig.savefig(svg, metadata={"Date": None})
    lines = svg.read_text(encoding="utf-8").splitlines()
    svg.write_text("".join(line.rstrip() + "\n" for line in lines), encoding="utf-8")
    plt.close(fig)


def workflow(study, benchmark, strict, external_chains):
    counts = study["candidate_chains"]
    fig, ax = plt.subplots(figsize=(8.7, 5.3), layout="constrained")
    ax.set(xlim=(0, 12), ylim=(0, 7.4))
    ax.axis("off")

    def box(x, y, w, title, content, color=BLUE, height=0.96):
        ax.add_patch(FancyBboxPatch((x, y), w, height, boxstyle="round,pad=0.03,rounding_size=0.14",
                                   facecolor="#F1F6F7", edgecolor=color, linewidth=1.25))
        ax.text(x + w / 2, y + height * 0.69, title, ha="center", va="center", color=INK,
                fontsize=10, fontweight="bold")
        ax.text(x + w / 2, y + height * 0.33, content, ha="center", va="center", color=INK, fontsize=8.25)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops={"arrowstyle": "->", "color": "#536776", "linewidth": 1.1})

    ax.text(0.15, 7.17, "PocketShift AI study design", color=INK, weight="bold", fontsize=15, va="top")
    box(0.2, 5.57, 3.35, "Official CryptoBench", f"{benchmark['benchmark_apo_structures']:,} apo structures")
    box(4.325, 5.57, 3.35, "Sequence-family audit", "RCSB clusters and exact matches")
    box(8.45, 5.57, 3.35, "Human apo cohort",
        f"{counts['train']} train · {counts['validation']} validation · {counts['test']} test")
    arrow(3.58, 6.05, 4.29, 6.05)
    arrow(7.71, 6.05, 8.42, 6.05)

    for x, title, body, color in (
        (0.2, "Sequence", "320 frozen ESM-2 values", TEAL),
        (4.325, "Static geometry", "8 Cα packing descriptors", BLUE),
        (8.45, "Harmonic network", "6 single-structure descriptors", ORANGE),
    ):
        box(x, 3.68, 3.35, title, body, color)
        arrow(x + 1.675, 3.65, 6, 2.95)
    ax.text(6, 5.08, "Residue features from the apo chain", ha="center", va="center", color=INK, fontsize=10)
    box(3.65, 1.94, 4.7, "Eight logistic models", "Training fit · validation selection and calibration")
    retained = strict["retained_chains"]
    box(0.8, 0.14, 4.6, "Sequence-screened experiment",
        f"{counts['test']} original test chains · frozen scores")
    box(6.6, 0.14, 4.6, "Structural holdout and controls",
        f"{retained['test']} internal test chains · {external_chains} external test chains")
    arrow(5.97, 1.91, 3.1, 1.17)
    arrow(6.03, 1.91, 8.9, 1.17)
    save(fig, "study_design")


def predictions(study, lock):
    archive = ROOT / "results/study/frozen_test_scores.json.gz"
    data = gzip.decompress(archive.read_bytes())
    if hashlib.sha256(data).hexdigest() != lock["scores_sha256"]:
        raise ValueError("Archived predictions do not match the holdout lock")
    if digest(ROOT / "build/study/cohort.json") != lock["cohort_sha256"]:
        raise ValueError("Run make notebooks before rebuilding residue-level manuscript panels")
    raw = json.loads(data)
    labels, _ = get_labels(ROOT, {"test"})
    if set(raw) != set(labels):
        raise ValueError("Scores and mapped labels cover different held-out structures")
    keys = sorted(raw)
    by_entry = {row["key"]: row["apo"] for row in read_json(ROOT / "build/study/cohort.json")}
    for key in keys:
        with np.load(ROOT / f"build/study/structural/{by_entry[key]}.npz") as arrays:
            if arrays["author"].tolist() != raw[key]["author_residues"]:
                raise ValueError(f"Frozen score order mismatch for {key}")
    models = ("full", study["selected_static_baseline"])
    truth = np.concatenate([labels[key] for key in keys])
    return truth, {
        name: {
            group: np.concatenate([raw[key][group][name] for key in keys])
            for group in ("scores", "calibrated")
        } for name in models
    }


def performance(study, lock):
    truth, vectors = predictions(study, lock)
    baseline = study["selected_static_baseline"]
    fig, panels = plt.subplots(2, 2, figsize=(10, 7.6), layout="constrained")

    def style(ax, letter, title):
        ax.set_title(f"{letter}   {title}", loc="left", weight="bold", color=INK)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#E5EBED", linewidth=0.6, zorder=0)
        ax.set_axisbelow(True)

    styles = [("full", "Full fusion", BLUE), (baseline, "Static geometry", ORANGE)]
    ax = panels[0, 0]
    style(ax, "A", "Pooled precision–recall")
    ax.axhline(truth.mean(), color="#78909A", linestyle="--", lw=1, label="Pooled prevalence")
    for name, label, color in styles:
        precision, recall, _ = precision_recall_curve(truth, vectors[name]["scores"])
        ax.step(recall, precision, where="post", color=color, label=label, lw=1.4)
    ax.set(xlim=(0, 1), ylim=(0, 1.02), xlabel="Recall", ylabel="Precision")
    ax.legend(fontsize=8, frameon=False)

    ax = panels[0, 1]
    style(ax, "B", "Paired ablation effects")
    contrast = study["secondary_ablation_contrasts"]
    rows = [
        ("Add ESM-2 to static + network", contrast["adding_esm_to_static_gnm"]),
        ("Add static geometry to ESM-2", contrast["adding_geometry_to_esm"]),
        ("Add network to ESM-2 + static", contrast["adding_gnm_to_esm_static"]),
    ]
    ax.axvline(0, color="#78909A", linestyle="--", lw=1)
    for y, (_, row) in enumerate(rows):
        value = row["difference"]
        low, high = row["ci_95"]
        ax.errorbar(value, y, xerr=[[value-low], [high-value]], fmt="o", color=BLUE, capsize=4)
    ax.set_yticks(range(len(rows)), [label for label, _ in rows], fontsize=8)
    ax.invert_yaxis()
    ax.set(xlabel="Change in macro AP (95% family interval)", ylim=(2.55, -0.55))

    ax = panels[1, 0]
    style(ax, "C", "Reliability after calibration")
    ax.plot([0, 1], [0, 1], color="#78909A", linestyle="--", lw=1, label="Ideal")
    for name, label, color in styles:
        bins = study["models"][name]["reliability_calibrated"]
        x = [r["mean_prediction"] for r in bins]
        y = [r["positive_fraction"] for r in bins]
        ax.plot(x, y, color=color, lw=1, label=label)
        ax.scatter(x, y, s=[9 + 2*np.sqrt(r["residues"]) for r in bins], color=color, alpha=0.63)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Mean predicted probability", ylabel="Observed positive fraction")
    ax.legend(fontsize=8, frameon=False, loc="upper left")

    ax = panels[1, 1]
    style(ax, "D", "Selective probability error")
    for name, label, color in styles:
        probability = vectors[name]["calibrated"]
        order = np.argsort(-np.abs(probability - 0.5), kind="stable")
        confidence = np.abs(probability[order] - 0.5)
        used = np.r_[np.where(np.diff(confidence) != 0)[0] + 1, len(order)]
        used = used[used >= len(order) * 0.05]
        brier = np.cumsum((probability[order] - truth[order]) ** 2)
        ax.plot(used / len(order), brier[used - 1] / used, color=color, label=label, lw=1.4)
    ax.set(xlim=(0.05, 1), xlabel="Fraction of held-out residues retained", ylabel="Brier error")
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    save(fig, "heldout_panels")


def overlap_figure(audit):
    structure = audit["structural_comparison"]
    cath = audit["cath"]
    proxy = audit["historical_pretraining_proxy"]
    total = proxy["heldout_examined"]
    both = cath["heldout_with_both_flags"]
    n_struct = structure["heldout_with_high_similarity"]
    n_cath = cath["heldout_sharing_superfamily"]
    other = audit["post_hoc_frozen_scores"]

    fig, (left, right) = plt.subplots(1, 2, figsize=(9.3, 3.6), layout="constrained")
    rows = [
        ("Both flags", both),
        ("US-align only", n_struct - both),
        ("CATH only", n_cath - both),
        ("Neither flag · CATH mapped", other["neither_flag_with_a_cath_mapping"]["n"]),
        ("Neither flag · CATH unmapped", other["neither_flag_without_a_cath_mapping"]["n"]),
    ]
    history = [
        ("Historical canonical present", proxy["canonical_available"]),
        ("Close alignment", proxy["construct_ge_95_identity_ge_90_coverage"]),
        ("Exact contiguous match", proxy["construct_exact_contiguous_matches_including_full"]),
        ("Exact full match", proxy["canonical_exact_full_matches"]),
    ]
    for ax, title, values, colors in (
        (left, "A   Structural audit flags", rows, [BLUE, BLUE, TEAL, "#A8BAC0", "#C7D2D4"]),
        (right, "B   Historical sequence matches", history, [TEAL, TEAL, TEAL, TEAL]),
    ):
        y = np.arange(len(values))
        ax.barh(y, [count for _, count in values], color=colors)
        ax.set_yticks(y, [label for label, _ in values], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlim(0, max(count for _, count in values) + 5)
        ax.set_xlabel(f"Held-out apo chains (n = {total})")
        ax.set_title(title, loc="left", weight="bold", color=INK, fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        for index, (_, count) in enumerate(values):
            ax.text(count + 0.75, index, str(count), va="center", color=INK, fontsize=8)
    save(fig, "overlap_audit")


def strict_holdout(original, result, split, comparison):
    fig, panels = plt.subplots(2, 2, figsize=(10.3, 7.5), layout="constrained")

    def style(ax, letter, title):
        ax.set_title(f"{letter}   {title}", loc="left", weight="bold", color=INK, fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#E5EBED", linewidth=0.6)
        ax.set_axisbelow(True)

    prior = "#9BAEB9"
    ax = panels[0, 0]
    style(ax, "A", "Chains after structural pruning")
    names = ("train", "validation", "test")
    y = np.arange(len(names))
    ax.barh(y, [split["original_chains"][k] for k in names], color=prior, height=0.52, label="Original")
    ax.barh(y, [split["retained_chains"][k] for k in names], color=BLUE, height=0.52, label="Stricter")
    for i, key in enumerate(names):
        ax.text(split["retained_chains"][key] + 2, i, str(split["retained_chains"][key]), va="center", fontsize=8)
        ax.text(split["original_chains"][key] + 2, i, str(split["original_chains"][key]), va="center", fontsize=8)
    ax.set(yticks=y, yticklabels=["Training", "Validation", "Test"], xlim=(0, 172), xlabel="Apo chains")
    ax.invert_yaxis()
    ax.legend(frameon=False, fontsize=8, loc="lower right")

    ax = panels[0, 1]
    style(ax, "B", f"AP on the same {comparison['retained_test_structures']} test chains")
    labels = {
        "onehot": "Residue identity", "esm": "ESM-2", "static_contacts": "Contact counts",
        "static_geometry": "Static geometry", "gnm": "Harmonic network",
        "esm_static": "ESM-2 + static", "static_gnm": "Static + network", "full": "Full fusion",
    }
    y = np.arange(len(labels))
    before = comparison["original_frozen_models_subset_macro_ap"]
    after = comparison["refit_models_subset_macro_ap"]
    ax.barh(y - .19, [before[name] for name in labels], height=.35, color=prior, label="Original fit")
    ax.barh(y + .19, [after[name] for name in labels], height=.35, color=BLUE, label="Stricter refit")
    ax.set_yticks(y, list(labels.values()), fontsize=8)
    ax.set(xlabel="Macro per-protein AP", xlim=(0, 0.4))
    ax.invert_yaxis()
    ax.legend(frameon=False, fontsize=8, loc="upper right")

    ax = panels[1, 0]
    style(ax, "C", "Full-fusion gain over static geometry")
    ax.axvline(0, color="#738C98", linestyle="--", linewidth=1)
    for i, (item, color) in enumerate(((original, "#657985"), (result, BLUE))):
        effect = item["primary_full_minus_static"]
        value = effect["difference"]
        if effect["ci_95"]:
            low, high = effect["ci_95"]
            ax.hlines(i, low, high, color=color, linewidth=2)
            ax.plot([low, high], [i, i], linestyle="none", marker="|", color=color, markersize=9)
        ax.scatter(value, i, color=color, zorder=3)
    ax.set_yticks([0, 1], [f"Original · {original['holdout_scored_structures']} chains",
                              f"Stricter · {result['holdout_scored_structures']} chains"], fontsize=9)
    ax.set(ylim=(1.55, -.55), xlabel="AP difference (95% component bootstrap interval)")
    ax.set_xlim(-0.06, 0.17)

    ax = panels[1, 1]
    style(ax, "D", "Brier error on stricter holdout")
    for index, name in enumerate(("static_geometry", "full")):
        row = result["models"][name]
        ax.plot([row["brier_raw"], row["brier_calibrated"]], [index, index], color="#B6C5C9", linewidth=2)
        ax.scatter(row["brier_raw"], index, color=ORANGE, label="Raw" if index == 0 else None)
        ax.scatter(row["brier_calibrated"], index, color=BLUE, label="Validation-calibrated" if index == 0 else None)
    ax.set_yticks([0, 1], ["Static geometry", "Full fusion"], fontsize=9)
    ax.set(ylim=(1.55, -.55), xlabel=f"Brier error on {result['holdout_residues']:,} held-out residues", xlim=(0.069, 0.082))
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    save(fig, "strict_holdout")


def size_controls(summary, fits, membership):
    fig, panels = plt.subplots(2, 2, figsize=(10.1, 7.45), layout="constrained")
    n = summary["repeated_pairs"]
    noise = np.random.default_rng(17)

    def style(ax, title):
        ax.set_title(title, loc="left", weight="bold", color=INK, fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#E5EBED", linewidth=0.6)
        ax.set_axisbelow(True)

    for ax, label, model, title, axis in (
        (panels[0, 0], "A", "full", "Full-fusion AP", "Macro per-protein AP"),
        (panels[0, 1], "B", "full_minus_static", "Fusion gain over static geometry", "Macro AP difference"),
    ):
        style(ax, f"{label}   {title}")
        for j, arm in enumerate(("small", "large"), 1):
            points = [fits[f"{arm}_{i:03d}"][model] for i in range(1, n + 1)]
            jitter = noise.uniform(-.14, .14, n)
            ax.scatter(j + jitter, points, s=11, color=BLUE, alpha=.33)
            ax.scatter(j, np.mean(points), s=43, marker="D", color=BLUE, zorder=3)
        ax.scatter(0, summary["strict"][model], s=46, marker="D", color=TEAL, zorder=4)
        ax.scatter(3, summary["full_pool"][model], s=46, marker="D", color=ORANGE, zorder=4)
        ax.set_xticks(range(4), ("Filtered\n55", "Matched\n55", "Nested\n72", "Full pool\n88"), fontsize=9)
        ax.set(xlim=(-.36, 3.36), ylabel=axis, xlabel="Training arm and chain count")

    ax = panels[1, 0]
    style(ax, "C   Paired AP contrasts")
    ax.axvline(0, color="#728994", linestyle="--", linewidth=1)
    for i, model in enumerate(("full", "static_geometry", "full_minus_static")):
        for offset, (name, color, label) in enumerate((
            ("matched_55_minus_strict_55", BLUE, "Matched 55 − filtered 55"),
            ("nested_72_minus_matched_55", ORANGE, "Nested 72 − matched 55"),
        )):
            row = summary["paired_effects"][model][name]
            y = i + (offset - .5) * .32
            low, high = row["ci_95"]
            ax.hlines(y, low, high, color=color, linewidth=1.7)
            ax.plot([low, high], [y, y], color=color, marker="|", linestyle="none")
            ax.scatter(row["difference"], y, color=color, label=label if i == 0 else None, zorder=3)
    ax.set_yticks([0, 1, 2], ("Full fusion", "Static geometry", "Fusion gain"), fontsize=9)
    ax.set(xlim=(-.055, .175), ylim=(2.84, -.65), xlabel="AP difference (95% test-component interval)")
    ax.legend(frameon=False, fontsize=8, loc="lower right")

    ax = panels[1, 1]
    style(ax, "D   Test-linked training fraction")
    pairs = np.array([
        [draw[arm]["linked_training_chains"] / len(draw[arm]["train_keys"]) for arm in ("small", "large")]
        for draw in membership["draws"]
    ])
    lo, hi = .27, .42
    line = np.array([lo, hi])
    tolerance = membership["config"]["linked_fraction_tolerance"]
    ax.fill_between(line, line - tolerance, line + tolerance, color="#E9F1F1", label="Matching tolerance")
    ax.plot(line, line, color="#728994", linestyle="--", linewidth=1)
    ax.scatter(*pairs.T, color=BLUE, alpha=.42, s=23, label="Paired draw")
    ax.set(xlim=(lo, hi), ylim=(lo, hi), xlabel="55-chain control", ylabel="72-chain extension")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    save(fig, "size_matched_controls")


def expanded_pool_figure(screen, summary, fits):
    fig, panels = plt.subplots(2, 2, figsize=(9.7, 7.1), layout="constrained")
    repeats = summary["repeated_pairs"]
    positions = ("original_filtered", "small", "large", "full_pool")
    sizes = summary["training_chains"]
    names = ("Original", "Expanded", "Nested", "Full pool")
    noise = np.random.default_rng(17)

    def style(ax, title):
        ax.set_title(title, loc="left", weight="bold", color=INK, fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#E5EBED", linewidth=0.6)
        ax.set_axisbelow(True)

    ax = panels[0, 0]
    style(ax, "A   Additional training entries")
    values = [screen["candidate_apo_entries"], screen["cath_eligible_representatives"],
              len(screen["added_train_chains"])]
    labels = ["Candidate apo entries", "Coverage and label checks", "Retained after screening"]
    y = np.arange(len(values))
    ax.barh(y, values, color=["#AABBC2", "#74A3AE", BLUE], height=.50)
    for i, value in enumerate(values):
        ax.text(value + .5, i, str(value), fontsize=9, va="center")
    ax.set_yticks(y, labels, fontsize=9)
    ax.invert_yaxis()
    ax.set(xlim=(0, 31), xlabel="Apo entries")

    for ax, title, model, ylabel in (
        (panels[0, 1], "B   Full-fusion AP on 34 fixed chains", "full", "Macro per-protein AP"),
        (panels[1, 1], "D   Fusion gain over static geometry", "full_minus_static", "Macro AP difference"),
    ):
        style(ax, title)
        for i, arm in enumerate(positions):
            if arm in ("small", "large"):
                values = [fits[f"{arm}_{j:03d}"][model] for j in range(1, repeats + 1)]
                ax.scatter(i + noise.uniform(-.14, .14, repeats), values, color=BLUE, alpha=.30, s=11)
                value = np.mean(values)
                color = BLUE
            else:
                value = summary[arm][model]
                color = TEAL if arm == "original_filtered" else ORANGE
            ax.scatter(i, value, marker="D", color=color, s=42, zorder=4)
        ax.set_xticks(range(4), [f"{label}\n{sizes[arm]}" for label, arm in zip(names, positions, strict=True)], fontsize=9)
        ax.set(xlim=(-.35, 3.35), ylabel=ylabel, xlabel="Training arm and chain count")

    ax = panels[1, 0]
    style(ax, "C   Paired full-fusion AP contrasts")
    ax.axvline(0, color="#728994", linestyle="--", linewidth=1)
    for y, (key, color) in enumerate((
        ("expanded_55_minus_original_55", TEAL), ("nested_64_minus_expanded_55", BLUE)
    )):
        row = summary["paired_effects"]["full"][key]
        left, right = row["ci_95"]
        ax.hlines(y, left, right, color=color, linewidth=2)
        ax.plot([left, right], [y, y], marker="|", linestyle="none", color=color)
        ax.scatter(row["difference"], y, color=color, zorder=3)
    ax.set_yticks([0, 1], ["Expanded 55 − original 55", "Nested 64 − expanded 55"], fontsize=9)
    ax.set(ylim=(1.60, -.60), xlim=(-.022, .018), xticks=[-.02, -.01, 0, .01],
           xlabel="AP difference (95% test-component interval)")
    save(fig, "expanded_pool_controls")


def external_figure(path):
    screen = read_json(path / "screening_summary.json")
    result = read_json(path / "heldout_metrics.json")["sources"]
    individual = read_json(path / "per_protein_metrics.json")
    cohort = {row["key"]: row["source"] for row in read_json(path / "cohort.json")}
    fig, panels = plt.subplots(2, 2, figsize=(10, 7.1), layout="constrained")
    sources = [("set_a", "Set A", BLUE), ("sets_bc", "Sets B+C", ORANGE)]

    def style(ax, title):
        ax.set_title(title, loc="left", weight="bold", color=INK, fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#E5EBED", linewidth=.55)
        ax.set_axisbelow(True)

    ax = panels[0, 0]
    style(ax, "A   External cohort screening")
    stages = ("source_chain", "eligible_metadata", "retained")
    y = np.arange(len(stages))
    for offset, (name, label, color) in enumerate(sources):
        values = [screen["sources"][name][stage] for stage in stages]
        positions = y + (offset - .5) * .33
        ax.barh(positions, values, color=color, height=.29, label=label)
        for i, value in enumerate(values):
            ax.text(value + .7, positions[i], str(value), va="center", fontsize=8)
    ax.set_yticks(y, ["Source entries", "Eligible human metadata", "Passed domain screen"], fontsize=9)
    ax.invert_yaxis()
    ax.set(xlabel="Apo chains", xlim=(0, 65))
    ax.legend(frameon=False, fontsize=8, loc="lower right")

    ax = panels[0, 1]
    style(ax, "B   AP by model and source")
    names = {
        "onehot": "Residue identity", "esm": "ESM-2", "static_contacts": "Contact counts",
        "static_geometry": "Static geometry", "gnm": "Harmonic network",
        "esm_static": "ESM-2 + static", "static_gnm": "Static + network", "full": "Full fusion",
    }
    y = np.arange(len(names))
    for offset, (name, label, color) in enumerate(sources):
        values = [result[name]["models"][model]["average_precision"] for model in names]
        ax.scatter(values, y + (offset - .5) * .30, color=color, s=29, label=label)
    ax.set_yticks(y, list(names.values()), fontsize=8.5)
    ax.invert_yaxis()
    ax.set(xlabel="Macro per-protein AP", xlim=(0, .27))
    ax.legend(frameon=False, fontsize=8, loc="upper right")

    ax = panels[1, 0]
    style(ax, "C   Full fusion minus static geometry")
    ax.axvline(0, color="#728994", linestyle="--", linewidth=1)
    rng = np.random.default_rng(28)
    for i, (name, label, color) in enumerate(sources):
        changes = [metrics["full"]["average_precision"] - metrics["static_geometry"]["average_precision"]
                   for key, metrics in individual.items() if cohort[key] == name]
        ax.scatter(changes, i + rng.uniform(-.12, .12, len(changes)), color=color, alpha=.34, s=22)
        effect = result[name]["full_minus_static"]
        if effect["ci_95"]:
            ax.hlines(i, *effect["ci_95"], color=color, linewidth=1.8)
            ax.plot(effect["ci_95"], [i, i], color=color, marker="|", linestyle="none")
        ax.scatter(effect["difference"], i, marker="D", color=color, s=42, zorder=4)
    ax.set_yticks([0, 1], [
        f"{label} · {result[name]['components']} "
        f"component{'s' if result[name]['components'] != 1 else ''}"
        for name, label, _ in sources
    ], fontsize=9)
    ax.set(ylim=(1.55, -.55), xlabel="Per-protein AP difference")

    ax = panels[1, 1]
    style(ax, "D   Closest development domains")
    max_tm = {key: 0.0 for key in cohort}
    with gzip.open(path / "domain_alignments.csv.gz", "rt", encoding="ascii") as source:
        for row in csv.DictReader(source):
            key = row["candidate"]
            if key in max_tm:
                max_tm[key] = max(max_tm[key], float(row["domain_tm"]))
    keys = sorted(cohort, key=lambda key: (cohort[key], max_tm[key]))
    color = {name: c for name, _, c in sources}
    ax.axvline(.5, color="#728994", linestyle="--", linewidth=1, label="Exclusion threshold")
    ax.scatter([max_tm[key] for key in keys], np.arange(len(keys)),
               color=[color[cohort[key]] for key in keys], s=28)
    ax.set_yticks(np.arange(len(keys)), keys, fontsize=8)
    ax.invert_yaxis()
    ax.set(xlim=(.10, .56), xlabel="Maximum domain-normalized TM-score")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    save(fig, "external_human_cohort")


def expanded_external_figure(path):
    manifest = read_json(path / "candidate_manifest.json")
    cohort = {row["key"]: row["source"] for row in read_json(path / "cohort.json")}
    metrics = read_json(path / "heldout_metrics.json")["sources"]
    per_chain = read_json(path / "per_protein_metrics.json")
    groups = [("cryptobank", "CryptoBank", BLUE), ("d3pm", "D3PM", ORANGE)]
    labels = [label for _, label, _ in groups]
    fig, panels = plt.subplots(2, 2, figsize=(10, 6.6), layout="constrained")

    def style(ax, title):
        ax.set_title(title, loc="left", fontsize=11, weight="bold", color=INK)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#E5EBED", linewidth=.55)
        ax.set_axisbelow(True)

    ax = panels[0, 0]
    style(ax, "A   Candidate attrition")
    stage = np.arange(3)
    for i, (source, label, color) in enumerate(groups):
        counts = [manifest["scope_pairs"][source]["selected"],
                  sum(value == source for value in cohort.values()), metrics[source]["evaluable_chains"]]
        ypos = stage + (i - .5) * .32
        ax.barh(ypos, counts, height=.28, label=label, color=color)
        for y, count in zip(ypos, counts, strict=True):
            ax.text(count + .75, y, str(count), va="center", fontsize=8)
    ax.set_yticks(stage, ["Metadata eligible", "Structural representatives", "Outcome mapped"])
    ax.invert_yaxis()
    ax.set_xlabel("Apo chains")
    ax.margins(x=.16)
    ax.legend(frameon=False, fontsize=8, loc="lower right")

    ax = panels[0, 1]
    style(ax, "B   Frozen model comparison")
    names = {"onehot": "Residue identity", "esm": "ESM-2", "static_contacts": "Contact counts",
             "static_geometry": "Static geometry", "gnm": "Harmonic network", "esm_static": "ESM-2 + static",
             "static_gnm": "Static + network", "full": "Full fusion"}
    y = np.arange(len(names))
    for i, (source, label, color) in enumerate(groups):
        if metrics[source]["evaluable_chains"]:
            ap = [metrics[source]["models"][model]["average_precision"] for model in names]
            ax.scatter(ap, y + (i - .5) * .27, color=color, s=26, label=label)
    ax.set_yticks(y, names.values(), fontsize=8.5)
    ax.invert_yaxis()
    ax.set(xlabel="Macro per-chain average precision", xlim=(0, None))

    ax = panels[1, 0]
    style(ax, "C   Full fusion minus static geometry")
    ax.axvline(0, color="#728994", linestyle="--", lw=1)
    rng = np.random.default_rng(67)
    for i, (source, _, color) in enumerate(groups):
        effect = metrics[source].get("full_minus_static")
        if effect is None:
            continue
        delta = [row["full"]["average_precision"] - row["static_geometry"]["average_precision"]
                 for key, row in per_chain.items() if cohort[key] == source]
        ax.scatter(delta, i + rng.uniform(-.14, .14, len(delta)), color=color, alpha=.36, s=22)
        if effect["ci_95"]:
            ax.hlines(i, *effect["ci_95"], color=color, lw=1.8)
            ax.plot(effect["ci_95"], [i, i], color=color, marker="|", linestyle="none")
        ax.scatter(effect["difference"], i, marker="D", color=color, s=40, zorder=4)
    ax.set_yticks([0, 1], labels)
    ax.set(ylim=(1.55, -.55), xlabel="Paired average precision difference")

    ax = panels[1, 1]
    style(ax, "D   Closest development domains")
    maxima = {key: 0.0 for key in cohort}
    with gzip.open(path / "domain_alignments.csv.gz", "rt", encoding="ascii") as handle:
        for row in csv.DictReader(handle):
            key = row["candidate"]
            if key in maxima:
                maxima[key] = max(maxima[key], float(row["domain_tm"]))
    ax.axvline(.5, color="#728994", linestyle="--", lw=1, label="Exclusion threshold")
    for i, (source, _, color) in enumerate(groups):
        values = [tm for key, tm in maxima.items() if cohort[key] == source]
        ax.scatter(values, i + rng.uniform(-.15, .15, len(values)), color=color, s=24, alpha=.74)
    ax.set_yticks([0, 1], labels)
    ax.set(ylim=(1.55, -.55), xlim=(.10, .55), xlabel="Maximum domain-normalized TM-score")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    save(fig, "expanded_external_human")


def bace1():
    path = ROOT / "results/pilot/bace1_residue_displacement.csv"
    summary = read_json(ROOT / "results/pilot/bace1_summary.json")
    with path.open(encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    def ca(prefix):
        return np.array([[float(row[prefix + axis]) for axis in "xyz"] for row in rows])

    apo, holo = ca("apo_"), ca("aligned_holo_")
    position = np.array([int(row["label_seq_id"]) for row in rows])
    displacement = np.array([float(row["displacement_angstrom"]) for row in rows])
    center = apo.mean(axis=0)
    _, _, axes = np.linalg.svd(apo - center, full_matrices=False)
    cuts = np.split(np.arange(len(position)), np.where(np.diff(position) > 1)[0] + 1)
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.55), layout="constrained")
    for coordinates, color, label in ((apo, BLUE, "Apo 3TPJ"), (holo, ORANGE, "Bound 3TPP")):
        projected = (coordinates - center) @ axes[:2].T
        for i, segment in enumerate(cuts):
            left.plot(*projected[segment].T, color=color, lw=0.9, alpha=0.73, label=label if i == 0 else None)
    left.set_title("A   Deposited BACE1 Cα traces", loc="left", weight="bold", color=INK)
    left.set(aspect="equal", xlabel="Apo principal axis 1 (Å)", ylabel="Apo principal axis 2 (Å)")
    left.legend(fontsize=8, frameon=False, loc="upper right")
    for segment in cuts:
        right.plot(position[segment], displacement[segment], color=BLUE, linewidth=1.3)
    right.axhline(summary["rmsd_angstrom"], color=ORANGE, linestyle="--", lw=1.0,
                  label=f"Global RMSD {summary['rmsd_angstrom']:.3f} Å")
    right.set_title("B   Matched-residue displacement", loc="left", weight="bold", color=INK)
    right.set(xlabel="Deposited construct position", ylabel="Cα displacement (Å)")
    right.legend(fontsize=8, frameon=False, loc="upper right")
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
    save(fig, "bace1_coordinates")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    study = ROOT / "results/study"
    overlap = read_json(ROOT / "results/overlap/overlap_summary.json")
    strict = ROOT / "results/strict_holdout"
    split = read_json(strict / "split_summary.json")
    original = read_json(study / "heldout_metrics.json")
    controls = ROOT / "results/size_controls"
    control_summary = read_json(controls / "summary.json")
    expanded = ROOT / "results/expanded_controls"
    expanded_screen = read_json(expanded / "screening_summary.json")
    external = ROOT / "results/new_cohort"
    new_external = ROOT / "results/expanded_external_human"
    metrics = read_json(new_external / "heldout_metrics.json")["sources"]
    external_chains = len(read_json(external / "cohort.json")) + sum(
        row["evaluable_chains"] for row in metrics.values()
    )
    workflow(read_json(study / "cohort_summary.json"), read_json(study / "family_audit.json"), split, external_chains)
    expanded_external_figure(new_external)
    external_figure(external)
    expanded_pool_figure(expanded_screen, read_json(expanded / "summary.json"),
                         read_json(expanded / "per_fit_macro_ap.json"))
    size_controls(control_summary, read_json(controls / "per_fit_macro_ap.json"),
                  read_json(controls / "membership_plan.json"))
    strict_holdout(original, read_json(strict / "heldout_metrics.json"), split,
                   read_json(strict / "matched_test_comparison.json"))
    overlap_figure(overlap)
    performance(original, read_json(study / "evaluation_lock.json"))
    bace1()


if __name__ == "__main__":
    main()
