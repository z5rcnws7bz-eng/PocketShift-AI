"""Find additional human training chains and construct a stricter expanded pool."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from audit_overlap import PDBe, cath_domains, chain_inputs, cohort_inputs, fetch
from pocketshift.cohort import STANDARD, family_components
from pocketshift.families import read_json
from pocketshift.features import observed_atoms
from pocketshift.labels import positive_author_ids
from pocketshift.model import digest
from pocketshift.provenance import write_json
from pocketshift.strict_holdout import eligible_chains, stricter_cohort
from pocketshift.study_data import download

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "build/expanded"
ARCHIVE = ROOT / "results/expanded_controls"


def new_candidates(original, config):
    entities = read_json(ROOT / "data/manifests/rcsb_family_snapshot.json")["entities"]
    families = family_components(entities)
    counts = Counter(row["apo"] for row in entities.values())
    seen = {row["apo"] for row in original}
    study = read_json(ROOT / "configs/study.json")
    return [
        {**row, "key": key, "family": families[key], "split": "train",
         "training_chain_projection": True}
        for key, row in sorted(entities.items())
        if row["fold"] in config["candidate_source_folds"] and row["apo"] not in seen
        and counts[row["apo"]] > 1 and row["cluster"] and "sequence" in row
        and row["taxonomy"] == [9606] and len(row["uniprot"]) == 1
        and not set(row["uniprot"]) & set(study["excluded_accessions"])
        and study["minimum_sequence_length"] <= len(row["sequence"]) <= study["maximum_sequence_length"]
        and set(row["sequence"]) <= set(STANDARD)
    ]


def prepare_candidates(candidates):
    paths = {row["apo"]: ROOT / f"data/raw/study/{row['apo']}.cif.gz" for row in candidates}
    input_manifest = ARCHIVE / "additional_coordinates.json"
    expected = read_json(input_manifest) if input_manifest.is_file() else {}
    domains_file = ARCHIVE / "additional_cath.json"

    def acquire(item):
        entry, path = item
        url = f"https://files.rcsb.org/download/{entry}.cif.gz"
        return entry, {"url": url, "sha256": download(url, path, expected.get(entry, {}).get("sha256"))}

    with ThreadPoolExecutor(max_workers=8) as pool:
        manifest = dict(pool.map(acquire, sorted(paths.items())))
        if domains_file.exists():
            domains = read_json(domains_file)
        else:
            def cache_domains(entry):
                apo = entry.lower()
                fetch(f"{PDBe}/{apo}", WORK / "cath" / f"{apo}.json", missing_ok=True)

            list(pool.map(cache_domains, sorted(paths)))

            def map_chain(row):
                positions, _, _ = observed_atoms(paths[row["apo"]], row)
                return cath_domains(row, {int(index) + 1 for index in positions}, WORK / "cath")
            domains = list(pool.map(map_chain, candidates))
    if set(paths) != set(manifest) or {r["key"] for r in domains} != {r["key"] for r in candidates}:
        raise ValueError("Incomplete additional coordinate or CATH evidence")
    write_json(WORK / "additional_coordinates.json", manifest)
    write_json(WORK / "additional_cath.json", domains)
    return {r["key"]: r for r in domains}


def representatives(rows, domains, coverage):
    chosen = {}
    for row in rows:
        key = row["key"]
        if key not in coverage:
            continue
        domain = domains[key]
        coverage_fraction = domain["classified_observed_residues"] / domain["observed_residues"]
        priority = (-coverage_fraction, -domain["observed_residues"], key)
        previous = chosen.get(row["apo"])
        if previous is None or priority < previous[0]:
            chosen[row["apo"]] = (priority, row)
    return [row for _, row in chosen.values()]


def projected_label_counts(row, annotations):
    _, author, _ = observed_atoms(ROOT / f"data/raw/study/{row['apo']}.cif.gz", row)
    author_ids = set(author.tolist())
    positive = positive_author_ids(row, annotations[row["apo"].lower()])
    matched = len(positive & author_ids)
    return {"observed": len(author_ids), "matched_positives": matched, "annotated_positives": len(positive)}


def read_pairs(path):
    with gzip.open(path, "rt", encoding="ascii") as handle:
        rows = list(csv.DictReader(handle))
    pairs = {(r["chain_a"], r["chain_b"]): (float(r["tm_a"]), float(r["tm_b"])) for r in rows}
    if len(pairs) != len(rows):
        raise ValueError("Duplicated structural comparison")
    return pairs


def additional_alignments(binary, original, extra, domains):
    previous = read_pairs(ROOT / "results/strict_holdout/structural_pairs.csv.gz")
    rows = {r["key"]: r for r in (*original, *extra)}
    required = set(itertools.combinations(sorted(rows), 2)) - previous.keys()
    archive = ARCHIVE / "additional_structural_pairs.csv.gz"
    if archive.exists() and binary is None:
        pairs = read_pairs(archive)
    else:
        if binary is None:
            raise ValueError("Supply the pinned --usalign binary to align new candidates")
        chain_inputs(ROOT, list(rows.values()), WORK)
        jobs = defaultdict(list)
        for a, b in sorted(required):
            jobs[a].append(b)

        def align(job):
            a, targets = job
            name = rows[a]["apo"]
            path = WORK / f"targets_{name}.txt"
            by_apo = {rows[key]["apo"]: key for key in targets}
            path.write_text("".join(f"{target}\n" for target in by_apo), encoding="ascii")
            run = subprocess.run(
                [str(binary), f"chains/{name}.pdb", "-dir2", "chains/", path.name,
                 "-suffix", ".pdb", "-outfmt", "2", "-ter", "0"],
                cwd=WORK, check=True, capture_output=True, text=True, timeout=240,
            )
            pairs = {}
            for record in csv.DictReader(io.StringIO(run.stdout), delimiter="\t"):
                observed_source = Path(record["#PDBchain1"].split(".pdb:")[0]).name
                b = by_apo[Path(record["PDBchain2"].split(".pdb:")[0]).name]
                if observed_source != name or (a, b) in pairs or (
                    int(record["L1"]), int(record["L2"])
                ) != (domains[a]["observed_residues"], domains[b]["observed_residues"]):
                    raise ValueError(f"Invalid structural alignment for {a}/{b}")
                pairs[(a, b)] = (float(record["TM1"]), float(record["TM2"]))
            if run.stderr or len(pairs) != len(targets):
                raise ValueError(f"Missing alignments or US-align error for {a}: {run.stderr}")
            return pairs

        with ThreadPoolExecutor(max_workers=8) as pool:
            pairs = dict(item for result in pool.map(align, jobs.items()) for item in result.items())
    if set(pairs) != required or not all(0 <= value <= 1 for pair in pairs.values() for value in pair):
        raise ValueError("Expanded structural comparisons are invalid or incomplete")
    text = io.StringIO(newline="")
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(("chain_a", "chain_b", "tm_a", "tm_b"))
    writer.writerows((a, b, *pairs[(a, b)]) for a, b in sorted(pairs))
    (WORK / "additional_structural_pairs.csv.gz").write_bytes(gzip.compress(text.getvalue().encode("ascii"), mtime=0))
    return {**previous, **pairs}


def screen(original, incoming, domains, pairs, rules, fixed):
    all_rows = original + incoming
    selected, membership, summary = stricter_cohort(all_rows, domains, pairs, rules)
    dropped_validation = fixed["validation"] - {r["key"] for r in selected if r["split"] == "validation"}
    bridging = set()
    if dropped_validation:
        crossing = {r["component"] for r in membership if r["key"] in dropped_validation}
        new_keys = {r["key"] for r in incoming}
        bridging = {r["key"] for r in membership if r["key"] in new_keys and r["component"] in crossing}
        kept = [r for r in all_rows if r["key"] not in bridging]
        kept_domains = {r["key"]: domains[r["key"]] for r in kept}
        kept_pairs = {(a, b): scores for (a, b), scores in pairs.items() if a not in bridging and b not in bridging}
        selected, membership, summary = stricter_cohort(kept, kept_domains, kept_pairs, rules)
    for role in ("validation", "test"):
        if {r["key"] for r in selected if r["split"] == role} != fixed[role]:
            raise ValueError(f"Expanded screening changed the fixed {role} partition")
    summary["bridging_new_chains_removed"] = sorted(bridging)
    return selected, membership, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--usalign", type=Path, help="Pinned US-align binary for new comparisons")
    args = parser.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    original, original_lock = cohort_inputs(ROOT)
    strict = ROOT / "results/strict_holdout"
    strict_lock = read_json(strict / "evaluation_lock.json")
    frozen = gzip.decompress((strict / "cohort.json.gz").read_bytes())
    if hashlib.sha256(frozen).hexdigest() != strict_lock["cohort_sha256"]:
        raise ValueError("Strict cohort digest does not match its lock")
    strict_rows = json.loads(frozen)
    fixed = {role: {r["key"] for r in strict_rows if r["split"] == role} for role in ("train", "validation", "test")}
    config_path = ROOT / "configs/expanded_pool_controls.json"
    rules = read_json(ROOT / "configs/strict_holdout.json")
    candidates = new_candidates(original, read_json(config_path))
    new_domains = prepare_candidates(candidates)
    new_keys = eligible_chains(new_domains, rules["minimum_cath_coverage_percent"])
    representatives_list = representatives(candidates, new_domains, new_keys)
    annotations = read_json(ROOT / "data/raw/cryptobench/dataset.json")
    label_counts = {r["key"]: projected_label_counts(r, annotations) for r in representatives_list}
    extra = [r for r in representatives_list if 0 < label_counts[r["key"]]["matched_positives"] < label_counts[r["key"]]["observed"]]

    old_domains = {r["key"]: r for r in read_json(ROOT / "results/overlap/cath_chain_domains.json")}
    original_keys = eligible_chains(old_domains, rules["minimum_cath_coverage_percent"])
    original_eligible = [r for r in original if r["key"] in original_keys]
    all_domains = old_domains | new_domains
    domains = {r["key"]: all_domains[r["key"]] for r in original_eligible + extra}

    # The first live acquisition can reuse the completed alignment stage in WORK.
    binary = args.usalign.resolve() if args.usalign else None
    pairs = additional_alignments(binary, original_eligible, extra, domains)
    selected, membership, summary = screen(original_eligible, extra, domains, pairs, rules, fixed)
    train = {r["key"] for r in selected if r["split"] == "train"}
    incoming = train - fixed["train"]
    summary.update({
        "candidate_chains": len(candidates), "candidate_apo_entries": len({r["apo"] for r in candidates}),
        "cath_eligible_representatives": len(representatives_list), "label_eligible_representatives": len(extra),
        "additional_alignments": len(pairs) - (len(original_eligible) * (len(original_eligible) - 1) // 2),
        "original_train_chains_retained": len(train & fixed["train"]),
        "original_train_chains_removed": sorted(fixed["train"] - train),
        "added_train_chains": sorted(incoming),
        "additional_structural_pairs_sha256": digest(WORK / "additional_structural_pairs.csv.gz"),
        "original_cohort_sha256": original_lock["cohort_sha256"],
        "previous_strict_cohort_sha256": strict_lock["cohort_sha256"],
        "config_sha256": digest(config_path),
    })
    write_json(WORK / "cohort.json", selected)
    write_json(WORK / "screening_summary.json", summary)
    write_json(WORK / "screening_membership.json", membership)
    write_json(WORK / "projected_labels.json", label_counts)
    print(summary, flush=True)
    if len(train) <= len(fixed["train"]):
        raise ValueError("Observed structural constraints prevent expansion with these candidates")


if __name__ == "__main__":
    main()
