"""Freeze, train, and evaluate the stricter retrospective human holdout."""
import argparse
import csv
import gzip
import io
import math
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path

from audit_overlap import chain_inputs, cohort_inputs
from pocketshift.evaluate import evaluate
from pocketshift.families import read_json
from pocketshift.labels import audit_development_labels
from pocketshift.model import digest, fit
from pocketshift.provenance import write_json
from pocketshift.strict_holdout import eligible_chains, pair_key, stricter_cohort

ROOT = Path(__file__).resolve().parents[1]
PUBLISHED = ROOT / "results/strict_holdout"
WORK = ROOT / "build/strict"
PARTITION = "Retrospective human subset separated by sequence-family, CATH superfamily, and whole-chain structural components"
ARTIFACTS = ("cohort.json", "frozen_models.json", "frozen_test_scores.json")


def original_pairs(eligible):
    pairs = {}
    path = ROOT / "results/overlap/structural_pairs.csv.gz"
    with gzip.open(path, "rt", encoding="ascii") as handle:
        for row in csv.DictReader(handle):
            a, b = row["test"], row["development"]
            if {a, b} <= eligible:
                values = (float(row["tm_test"]), float(row["tm_development"]))
                pairs[pair_key(a, b)] = values if a < b else values[::-1]
    return pairs


def align_query(binary, entry, targets):
    source = WORK / f"{entry}.txt"
    source.write_text("".join(f"{name}\n" for name in targets), encoding="ascii")
    result = subprocess.run(
        [str(binary), f"chains/{entry}.pdb", "-dir2", "chains/", source.name,
         "-suffix", ".pdb", "-outfmt", "2", "-ter", "0"],
        cwd=WORK, check=True, capture_output=True, text=True, timeout=240,
    )
    if result.stderr:
        raise ValueError(f"US-align reported an error for {entry}: {result.stderr}")
    (WORK / "alignments" / f"{entry}.tsv").write_text(result.stdout, encoding="ascii")


def add_alignments(pairs, required, by_apo, domains, cohort, binary):
    jobs = defaultdict(list)
    for a, b in sorted(required - pairs.keys()):
        left, right = a.split(":")[0], b.split(":")[0]
        jobs[left].append(right)
    if binary is not None:
        eligible = {key for pair in required for key in pair}
        chain_inputs(ROOT, [row for row in cohort if row["key"] in eligible], WORK)
        (WORK / "alignments").mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(lambda job: align_query(binary, *job), jobs.items()))
    for entry, targets in jobs.items():
        observed = set()
        path = WORK / "alignments" / f"{entry}.tsv"
        with path.open(encoding="ascii") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                source = Path(row["#PDBchain1"].split(".pdb:")[0]).name
                other = Path(row["PDBchain2"].split(".pdb:")[0]).name
                if source != entry or other not in targets or other in observed:
                    raise ValueError(f"Unexpected structural comparison {source}/{other}")
                observed.add(other)
                a, b = by_apo[source], by_apo[other]
                if (int(row["L1"]), int(row["L2"])) != (
                    domains[a]["observed_residues"], domains[b]["observed_residues"],
                ):
                    raise ValueError(f"US-align lengths disagree with the archive for {a}/{b}")
                pairs[(a, b)] = (float(row["TM1"]), float(row["TM2"]))
        if set(targets) != observed:
            raise ValueError(f"Missing eligible alignments for {entry}")


def write_archive(path, content):
    path.write_bytes(gzip.compress(content, mtime=0))


def get_pairs(cohort, domains, eligible, binary):
    required = set(combinations(sorted(eligible), 2))
    archive = PUBLISHED / "structural_pairs.csv.gz"
    if archive.exists() and binary is None:
        with gzip.open(archive, "rt", encoding="ascii") as source:
            rows = list(csv.DictReader(source))
        pairs = {(row["chain_a"], row["chain_b"]): (float(row["tm_a"]), float(row["tm_b"])) for row in rows}
        if len(pairs) != len(rows):
            raise ValueError("Duplicate archived structural pair")
    else:
        pairs = original_pairs(eligible)
        by_apo = {row["apo"]: row["key"] for row in cohort}
        add_alignments(pairs, required, by_apo, domains, cohort, binary)
    if set(pairs) != required or not all(
        math.isfinite(value) and 0 <= value <= 1 for scores in pairs.values() for value in scores
    ):
        raise ValueError("Structural pair archive is incomplete or has invalid scores")
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("chain_a", "chain_b", "tm_a", "tm_b"))
    writer.writerows((a, b, *pairs[(a, b)]) for a, b in sorted(pairs))
    write_archive(WORK / "structural_pairs.csv.gz", stream.getvalue().encode("ascii"))
    return pairs


def prepare():
    source = ROOT / "build/study"
    isolated = WORK / "replay"
    output = isolated / "build/study"
    output.mkdir(parents=True, exist_ok=True)
    links = {
        isolated / "data": ROOT / "data",
        isolated / "configs": ROOT / "configs",
        output / "embedding": source / "embedding",
        output / "structural": source / "structural",
    }
    for link, target in links.items():
        if not target.is_dir():
            raise ValueError(f"Missing original study cache {target}. Run make notebooks.")
        if not link.exists():
            link.symlink_to(target, target_is_directory=True)
        elif not link.is_symlink() or link.resolve() != target.resolve():
            raise ValueError(f"Unexpected replay location {link}")
    return isolated, output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--usalign", type=Path, help="Regenerate the additional pairs with the pinned binary")
    parser.add_argument("--split-only", action="store_true", help="Check and freeze membership before opening labels")
    args = parser.parse_args()

    cohort, original_lock = cohort_inputs(ROOT)
    config = ROOT / "configs/strict_holdout.json"
    rules = read_json(config)
    domain_path = ROOT / "results/overlap/cath_chain_domains.json"
    domains = {row["key"]: row for row in read_json(domain_path)}
    eligible = eligible_chains(domains, rules["minimum_cath_coverage_percent"])
    WORK.mkdir(parents=True, exist_ok=True)
    pairs = get_pairs(cohort, domains, eligible, args.usalign.resolve() if args.usalign else None)
    retained, membership, summary = stricter_cohort(cohort, domains, pairs, rules)
    summary.update({
        "rules": rules,
        "structural_pairs_sha256": digest(WORK / "structural_pairs.csv.gz"),
        "split_rule_sha256": digest(config),
        "cath_sha256": digest(domain_path),
        "original_cohort_sha256": original_lock["cohort_sha256"],
        "retrospective": True,
    })
    write_json(WORK / "split_summary.json", summary)
    write_json(WORK / "split_membership.json", membership)
    print(summary["retained_chains"], summary["retained_components"], summary["cross_partition_checks"], flush=True)
    if args.split_only:
        return

    isolated, output = prepare()
    write_json(output / "cohort.json", retained)
    source_status = read_json(ROOT / "build/study/structure_status.json")
    keys = {row["key"] for row in retained}
    status = [row for row in source_status if row["key"] in keys and "observed" in row]
    if len(status) != len(retained):
        raise ValueError("Original structure feature cache does not cover the stricter cohort")
    write_json(output / "structure_status.json", status)
    audit_development_labels(isolated)
    fit(isolated)
    report = evaluate(isolated, partition=PARTITION)
    all_original = read_json(ROOT / "results/study/per_protein_ap.json")
    new_ap = read_json(output / "per_protein_ap.json")
    original_report = read_json(ROOT / "results/study/heldout_metrics.json")
    matched = {
        name: sum(all_original[key][name] for key in new_ap) / len(new_ap)
        for name in report["models"]
    }
    comparison = {
        "retained_test_structures": len(new_ap),
        "original_frozen_models_subset_macro_ap": matched,
        "refit_models_subset_macro_ap": {name: row["macro_ap"] for name, row in report["models"].items()},
        "original_selected_static": original_report["selected_static_baseline"],
        "refit_selected_static": report["selected_static_baseline"],
        "original_predictions_sha256": original_lock["scores_sha256"],
    }
    write_json(output / "matched_test_comparison.json", comparison)
    for name in ARTIFACTS:
        write_archive(WORK / (name + ".gz"), (output / name).read_bytes())
    print(report["primary_full_minus_static"], flush=True)


if __name__ == "__main__":
    main()
