"""Screen an independent set of new human apo structures before inference."""
import argparse
from collections import Counter
from pathlib import Path

from audit_overlap import cohort_inputs
from pocketshift.families import read_json
from pocketshift.model import digest
from pocketshift.provenance import write_json
from prepare_new_cohort import (
    ARCHIVE as FIRST_EXTERNAL, ROOT, align, coordinate_evidence, expanded_inputs, screen_graph,
)
from screen_new_cohort_domains import domain_alignments, domain_records, relatedness, write_domains

WORK = ROOT / "build/expanded_external_human"
ARCHIVE = ROOT / "results/expanded_external_human"


def previous_inputs():
    original, _ = cohort_inputs(ROOT)
    expanded, development, _, lock = expanded_inputs()
    previous_external = read_json(FIRST_EXTERNAL / "cohort.json")
    return original + expanded + previous_external, development, previous_external, lock


def screen(manifest, binary, workers):
    _, development, previous_external, lock = previous_inputs()
    candidates = {row["key"]: row for row in manifest["candidates"]}
    if len(candidates) != len(manifest["candidates"]):
        raise ValueError("Repeated chain in prospective candidate manifest")
    anchors = development + previous_external
    evidence = coordinate_evidence(candidates, work=WORK, archive=ARCHIVE)
    valid = {
        key: rec for key, rec in evidence["domain_rows"].items()
        if "coordinate_error" not in rec
    }
    usable = {key: candidates[key] for key in valid}
    coverage = {}
    for filename in (
        "overlap/cath_chain_domains.json", "expanded_controls/additional_cath.json",
    ):
        coverage.update({row["key"]: row for row in read_json(ROOT / "results" / filename)})
    old_coverage = read_json(FIRST_EXTERNAL / "candidate_evidence.json")["domain_rows"]
    coverage.update({row["key"]: old_coverage[row["key"]] for row in previous_external})
    combined = {row["key"]: coverage[row["key"]] for row in anchors} | valid
    lengths = {key: item["observed_residues"] for key, item in combined.items()}

    pairs = align(binary, usable, anchors, combined, work=WORK, archive_dir=ARCHIVE, workers=workers)
    domains = write_domains(
        development, domain_records(development, coverage), export=binary is not None, work=WORK,
    )
    comparisons = domain_alignments(
        binary, usable, domains, lengths, work=WORK, archive=ARCHIVE, workers=workers,
    )
    threshold = read_json(ROOT / "configs/strict_holdout.json")["minimum_bidirectional_tm_score"]
    adjusted, domain_flags, short_flags = relatedness(
        pairs, comparisons, domains, lengths, usable, threshold,
    )
    survivors = screen_graph(usable, anchors, combined, adjusted, threshold)
    representatives = {}
    for row in sorted(survivors.values(), key=lambda item: (item["source"], item["key"])):
        representatives.setdefault(row["family"], row)
    cohort = sorted(representatives.values(), key=lambda row: row["key"])
    selected = {row["key"] for row in cohort}
    if any(domain_flags[key] or short_flags[key] for key in selected):
        raise ValueError("A retained representative matched an anchor chain or domain")
    if not cohort:
        raise ValueError("No external representatives survived the structural screen")

    disposition = {
        key: (
            "invalid_coordinates" if key not in valid else
            "linked_to_reference" if key not in survivors else
            "retained_representative" if key in selected else "other_chain_in_retained_component"
        )
        for key in candidates
    }
    result = {
        "anchor_counts": dict(Counter(row["split"] for row in development)),
        "prior_external_anchors": len(previous_external),
        "prior_external_components": len({row["family"] for row in previous_external}),
        "development_domains": len(domains),
        "manifest_candidates": len(candidates),
        "valid_coordinates": len(valid),
        "unlinked_candidate_chains": len(survivors),
        "retained_components": len(cohort),
        "retained_keys": sorted(selected),
        "retained_development_pairs": len(cohort) * len(development),
        "retained_development_domain_pairs": len(cohort) * len(domains),
        "retained_prior_external_pairs": len(cohort) * len(previous_external),
        "retained_cross_links": 0,
        "model_sha256": lock["fit"]["full_pool"]["models_sha256"],
    }
    for path in ("candidate_manifest.json", "new_structural_pairs.csv.gz", "domain_alignments.csv.gz"):
        result[path.removesuffix(".json").removesuffix(".csv.gz") + "_sha256"] = digest(WORK / path)
    write_json(WORK / "screening_membership.json", {
        key: {"disposition": item, "family": survivors.get(key, {}).get("family"),
              "domain_flags": domain_flags[key], "shorter_chain_flags": short_flags[key]}
        for key, item in disposition.items()
    })
    write_json(WORK / "cohort.json", cohort)
    write_json(WORK / "screening_summary.json", result)
    print(result, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--usalign", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    path = ARCHIVE / "candidate_manifest.json"
    if not path.is_file():
        path = WORK / path.name
    manifest = read_json(path)
    write_json(WORK / path.name, manifest)
    screen(manifest, args.usalign.resolve() if args.usalign else None, args.workers)


if __name__ == "__main__":
    main()
