"""Build the external human cohort without retrieving per-residue labels."""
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

from audit_overlap import cath_domains, chain_inputs, cohort_inputs
from prepare_expanded_pool import read_pairs
from pocketshift.cohort import STANDARD
from pocketshift.families import CLUSTERS_SHA, CLUSTERS_URL, metadata_batch, read_json
from pocketshift.features import observed_atoms
from pocketshift.model import digest
from pocketshift.provenance import write_json
from pocketshift.strict_holdout import eligible_chains, pair_key
from pocketshift.study_data import download

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "build/new_cohort"
ARCHIVE = ROOT / "results/new_cohort"
SOURCE = "https://raw.githubusercontent.com/shaneraphel/geoaudit-cryptobench/b2da11bfbf926861f91bbb8e3328fe4415e9c565/"
MANIFESTS = {
    "set_a": ("external_manifest.json", "88d3d28bac2e34b4e450a252d1a3523f02f6a231a832543a287f58321073475a"),
    "sets_bc": ("setbc_manifest.json", "789526b433b3d1920bcf6bc84fd169493d068df0270d34c9241f9b62e4529dbf"),
}


def expanded_inputs():
    folder = ROOT / "results/expanded_controls"
    content = gzip.decompress((folder / "cohort.json.gz").read_bytes())
    plan = read_json(folder / "membership_plan.json")
    lock = read_json(folder / "prediction_lock.json")
    if hashlib.sha256(content).hexdigest() != plan["expanded_cohort_sha256"]:
        raise ValueError("The 67-chain cohort archive failed its hash check")
    if digest(folder / "membership_plan.json") != lock["plan_sha256"]:
        raise ValueError("The expanded training plan differs from its lock")
    all_rows = json.loads(content)
    anchors = [row for row in all_rows if row["split"] in ("train", "validation")]
    return all_rows, anchors, plan, lock


def source_rows():
    rows = {}
    for name, (filename, expected) in MANIFESTS.items():
        path = WORK / filename
        download(SOURCE + "data/external/" + filename, path, expected)
        for row in read_json(path)["entries"]:
            key = f"{row['pdb'].upper()}:{row['chain']}"
            if key in rows:
                raise ValueError(f"Repeated source apo chain: {key}")
            rows[key] = {**row, "source": name}
    return rows


def human_candidates(sources, previous, *, work=WORK, archive=ARCHIVE, entries=None):
    path = archive / "human_metadata.json"
    if path.exists():
        metadata = read_json(path)
        write_json(work / "human_metadata.json", metadata)
        return metadata
    if entries is None:
        ids = sorted({row["pdb"].upper() for row in sources.values()})
        with ThreadPoolExecutor(max_workers=4) as pool:
            entries = {e["rcsb_id"]: e for batch in pool.map(metadata_batch, (ids[i:i+25] for i in range(0, len(ids), 25)))
                       for e in batch if e}
    previous_entries = {row["apo"] for row in previous}
    previous_accessions = {u for row in previous for u in row["uniprot"]} | {"P56817"}
    rows = {}
    dispositions = {}
    for key, source in sources.items():
        apo, chain = key.split(":", 1)
        matches = []
        for entity in entries.get(apo, {}).get("polymer_entities") or []:
            for instance in entity.get("polymer_entity_instances") or []:
                ids = instance["rcsb_polymer_entity_instance_container_identifiers"]
                if ids["auth_asym_id"] == chain:
                    matches.append((entity, ids["asym_id"]))
        if len(matches) != 1:
            dispositions[key] = "unresolved_author_chain"
            continue
        entity, label_chain = matches[0]
        taxonomy = {r["ncbi_taxonomy_id"] for r in entity.get("rcsb_entity_source_organism") or []}
        uniprot = entity["rcsb_polymer_entity_container_identifiers"].get("uniprot_ids") or []
        sequence = "".join(((entity.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or "").split())
        if taxonomy != {9606} or len(uniprot) != 1:
            dispositions[key] = "not_single_human_accession"
        elif apo in previous_entries or previous_accessions.intersection(uniprot):
            dispositions[key] = "previous_pocketshift_entry_or_accession"
        elif not 40 <= len(sequence) <= 700 or set(sequence) - set(STANDARD):
            dispositions[key] = "ineligible_construct"
        else:
            rows[key] = {
                "key": key, "apo": apo, "chain": chain, "label_chain": label_chain, "split": "test",
                "source": source["source"], "uniprot": uniprot, "taxonomy": [9606],
                "entity": entity["rcsb_id"], "sequence": sequence, "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            }
    path = ROOT / "data/raw/families/clusters-by-entity-30.txt"
    download(CLUSTERS_URL, path, CLUSTERS_SHA)
    wanted = {row["entity"] for row in rows.values()}
    index = {}
    with path.open(encoding="ascii") as handle:
        for line in handle:
            members = line.split()
            for entity in wanted.intersection(members):
                index[entity] = min(members)
    for key, row in list(rows.items()):
        row["cluster"] = index.get(row["entity"])
        if not row["cluster"]:
            dispositions[key] = "sequence_cluster_unavailable"
            del rows[key]
    result = {"rows": rows, "pre_structure_dispositions": dispositions}
    write_json(work / "human_metadata.json", result)
    return result


def coordinate_evidence(candidates, *, work=WORK, archive=ARCHIVE):
    cached = archive / "candidate_evidence.json"
    if cached.exists():
        evidence = read_json(cached)
        expected = evidence["coordinate_manifest"]
    else:
        evidence, expected = {}, {}

    def acquire(row):
        apo = row["apo"]
        url = f"https://files.rcsb.org/download/{apo}.cif.gz"
        path = ROOT / f"data/raw/study/{apo}.cif.gz"
        return apo, {"url": url, "sha256": download(url, path, expected.get(apo, {}).get("sha256"))}

    with ThreadPoolExecutor(max_workers=8) as pool:
        unique = {r["apo"]: r for r in candidates.values()}
        manifest = dict(pool.map(acquire, unique.values()))

        def inspect(row):
            path = ROOT / f"data/raw/study/{row['apo']}.cif.gz"
            try:
                positions, _, _ = observed_atoms(path, row)
            except ValueError as exc:
                return row["key"], {"coordinate_error": str(exc).replace(str(ROOT) + "/", "")}
            return row["key"], cath_domains(row, {int(position) + 1 for position in positions}, work / "cath")

        domains = evidence["domain_rows"] if evidence else dict(pool.map(inspect, candidates.values()))
    if set(domains) != set(candidates) or (expected and manifest != expected):
        raise ValueError("Candidate evidence does not match the archived inputs")
    result = {"coordinate_manifest": manifest, "domain_rows": domains}
    write_json(work / "candidate_evidence.json", result)
    return result


def align(binary, retained_metadata, anchors, domains, *, filename="new_structural_pairs.csv.gz",
          work=WORK, archive_dir=ARCHIVE, workers=8):
    old = read_pairs(ROOT / "results/strict_holdout/structural_pairs.csv.gz")
    old.update(read_pairs(ROOT / "results/expanded_controls/additional_structural_pairs.csv.gz"))
    rows = {r["key"]: r for r in anchors} | retained_metadata
    required = set(itertools.combinations(sorted(rows), 2))
    previous = {pair: old[pair] for pair in required if pair in old}
    missing = required - previous.keys()
    archive = archive_dir / filename
    if not missing:
        result = {}
    elif archive.exists() and binary is None:
        result = read_pairs(archive)
    else:
        if binary is None:
            raise ValueError("Supply the study's pinned --usalign binary")
        if len({r["apo"] for r in rows.values()}) != len(rows):
            raise ValueError("Structural screen expects one author chain per apo entry")
        chain_inputs(ROOT, rows.values(), work)
        tasks = defaultdict(list)
        for a, b in sorted(missing):
            tasks[a].append(b)

        def search(task):
            a, targets = task
            apo = rows[a]["apo"]
            by_apo = {rows[key]["apo"]: key for key in targets}
            target = work / f"targets_{apo}.txt"
            target.write_text("".join(name + "\n" for name in by_apo), encoding="ascii")
            run = subprocess.run(
                [str(binary), f"chains/{apo}.pdb", "-dir2", "chains/", target.name,
                 "-suffix", ".pdb", "-outfmt", "2", "-ter", "0"],
                cwd=work, check=True, capture_output=True, text=True, timeout=600,
            )
            if run.stderr:
                raise ValueError(f"US-align error for {a}: {run.stderr}")
            pairs = {}
            for record in csv.DictReader(io.StringIO(run.stdout), delimiter="\t"):
                source = Path(record["#PDBchain1"].split(".pdb:")[0]).name
                b = by_apo[Path(record["PDBchain2"].split(".pdb:")[0]).name]
                if source != apo or (a, b) in pairs or (
                    int(record["L1"]), int(record["L2"])
                ) != (domains[a]["observed_residues"], domains[b]["observed_residues"]):
                    raise ValueError(f"US-align chain mapping mismatch: {a}/{b}")
                pairs[a, b] = (float(record["TM1"]), float(record["TM2"]))
            return pairs

        with ThreadPoolExecutor(max_workers=workers) as pool:
            result = {pair: values for block in pool.map(search, tasks.items()) for pair, values in block.items()}
    if set(result) != missing or not all(0 <= v <= 1 for scores in result.values() for v in scores):
        raise ValueError("Incomplete or invalid new structural pairs")
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("chain_a", "chain_b", "tm_a", "tm_b"))
    writer.writerows((a, b, *result[a, b]) for a, b in sorted(result))
    (work / filename).write_bytes(gzip.compress(stream.getvalue().encode("ascii"), mtime=0))
    return previous | result


def screen_graph(candidates, anchors, domains, pairs, cutoff):
    rows = {row["key"]: row for row in anchors} | candidates
    parent = dict(zip(rows, rows, strict=True))

    def component(key):
        while parent[key] != key:
            parent[key] = parent[parent[key]]
            key = parent[key]
        return key

    def join(a, b):
        low, high = sorted((component(a), component(b)))
        parent[high] = low

    owner = {}
    for key, row in sorted(rows.items()):
        tags = [("cluster", row["cluster"]), ("sequence", row["sequence_sha256"])]
        tags += [("accession", item) for item in row["uniprot"]]
        tags += [("cath", code) for code in domains[key]["superfamilies"]]
        if key not in candidates:
            tags += [("prior_component", row["family"])]
        for tag in tags:
            if tag[1] is not None:
                join(key, owner.setdefault(tag, key))
    for (a, b), score in pairs.items():
        if min(score) >= cutoff:
            join(a, b)
    blocked = {component(row["key"]) for row in anchors}
    return {key: {**row, "family": component(key)} for key, row in candidates.items() if component(key) not in blocked}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--usalign", type=Path)
    args = parser.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    original, _ = cohort_inputs(ROOT)
    expanded, anchors, plan, lock = expanded_inputs()
    sources = source_rows()
    metadata = human_candidates(sources, original + expanded)
    evidence = coordinate_evidence(metadata["rows"])
    domains = evidence["domain_rows"]
    rules = read_json(ROOT / "configs/strict_holdout.json")
    valid_domains = {key: rec for key, rec in domains.items() if "coordinate_error" not in rec}
    covered = eligible_chains(valid_domains, rules["minimum_cath_coverage_percent"])
    candidates = {key: row for key, row in metadata["rows"].items() if key in covered}
    anchor_domains = {}
    for file in ("results/overlap/cath_chain_domains.json", "results/expanded_controls/additional_cath.json"):
        anchor_domains.update({row["key"]: row for row in read_json(ROOT / file)})
    combined = {r["key"]: anchor_domains[r["key"]] for r in anchors} | valid_domains
    counts = Counter((row["source"], "source_chain") for row in sources.values())
    for key in metadata["rows"]:
        counts[sources[key]["source"], "eligible_metadata"] += 1
    for key in candidates:
        counts[sources[key]["source"], "adequate_cath"] += 1
    print("Pre-alignment counts:", dict(counts), flush=True)
    filename = "initial_cath_structural_pairs.csv.gz"
    pairs = align(
        args.usalign.resolve() if args.usalign else None, candidates, anchors, combined, filename=filename,
    )
    retained = screen_graph(candidates, anchors, combined, pairs, rules["minimum_bidirectional_tm_score"])
    dispositions = metadata["pre_structure_dispositions"].copy()
    for key in metadata["rows"]:
        if key not in valid_domains:
            dispositions[key] = "invalid_observed_coordinates"
        elif key not in covered:
            dispositions[key] = "cath_coverage_below_threshold"
        elif key not in retained:
            dispositions[key] = "connected_to_training_or_validation"
        else:
            dispositions[key] = "retained"
            counts[sources[key]["source"], "retained"] += 1
    for key, row in retained.items():
        for anchor in anchors:
            other = anchor["key"]
            if (row["cluster"] == anchor["cluster"] or row["sequence_sha256"] == anchor["sequence_sha256"]
                or bool(set(row["uniprot"]) & set(anchor["uniprot"]))
                or bool(combined[key]["superfamilies"].keys() & combined[other]["superfamilies"].keys())
                or min(pairs[pair_key(key, other)]) >= rules["minimum_bidirectional_tm_score"]):
                raise ValueError("A retained external chain is directly linked to development")
    summary = {
        "source_counts": {source: {stage: counts[source, stage] for stage in (
            "source_chain", "eligible_metadata", "adequate_cath", "retained")} for source in MANIFESTS},
        "training_anchors": sum(row["split"] == "train" for row in anchors),
        "validation_anchors": sum(row["split"] == "validation" for row in anchors),
        "cross_pairs_checked_for_retained": len(anchors) * len(retained),
        "structural_or_sequence_links_for_retained": 0,
        "new_pairs_sha256": digest(WORK / filename),
        "retained_keys": sorted(retained),
        "retained_components": len({row["family"] for row in retained.values()}),
        "expanded_cohort_sha256": plan["expanded_cohort_sha256"],
        "model_sha256": lock["fit"]["full_pool"]["models_sha256"],
    }
    write_json(WORK / "initial_cath_membership.json", dispositions)
    write_json(WORK / "initial_cath_cohort.json", list(retained.values()))
    write_json(WORK / "initial_cath_screen.json", summary)
    print(summary, flush=True)


if __name__ == "__main__":
    main()
