"""Freeze a human, single-chain subset with disjoint sequence-family components."""
from collections import Counter, defaultdict

from pocketshift.families import read_json
from pocketshift.provenance import write_json

STANDARD = "ACDEFGHIKLMNPQRSTVWY"


def family_components(entities: dict) -> dict:
    parent = {key: key for key in entities}

    def find(key):
        while key != parent[key]:
            parent[key] = parent[parent[key]]
            key = parent[key]
        return key

    owners = {}
    for key, item in sorted(entities.items()):
        links = [("apo", item["apo"])]
        links.extend((field, item[field]) for field in ("cluster", "sequence_sha256") if item[field])
        links.extend(("uniprot", accession) for accession in item["uniprot"])
        for link in links:
            previous = owners.setdefault(link, key)
            left, right = sorted((find(key), find(previous)))
            parent[right] = left
    return {key: find(key) for key in entities}


def freeze_cohort(root):
    config = read_json(root / "configs/study.json")
    output = root / "build/study"
    entities = read_json(output / "entity_map.json")
    components = family_components(entities)
    test_families = {
        components[key] for key, item in entities.items() if item["fold"] == "test"
    }
    validation_families = {
        components[key] for key, item in entities.items()
        if item["fold"] == config["validation_source_fold"]
    } - test_families

    entry_chains = Counter(item["apo"] for item in entities.values())
    options = []
    attrition = Counter()
    for key, item in sorted(entities.items()):
        if entry_chains[item["apo"]] != 1:
            reason = "multiple_annotated_chains"
        elif "sequence" not in item or not item["cluster"]:
            reason = "not_unambiguous_human_clustered_entity"
        elif set(item["uniprot"]) & set(config["excluded_accessions"]):
            reason = "reserved_disease_case"
        elif not config["minimum_sequence_length"] <= len(item["sequence"]) <= config["maximum_sequence_length"]:
            reason = "construct_length_out_of_range"
        elif set(item["sequence"]) - set(STANDARD):
            reason = "nonstandard_sequence"
        else:
            family = components[key]
            if item["fold"] == "test":
                split = "test"
            elif family in test_families:
                reason = "test_family_removed_from_development"
                attrition[reason] += 1
                continue
            elif item["fold"] == config["validation_source_fold"]:
                split = "validation"
            elif family in validation_families:
                reason = "validation_family_removed_from_training"
                attrition[reason] += 1
                continue
            else:
                split = "train"
            options.append({**item, "key": key, "family": family, "split": split})
            continue
        attrition[reason] += 1

    by_split = defaultdict(set)
    for item in options:
        by_split[item["split"]].add(item["family"])
    counts = Counter(item["split"] for item in options)
    if set(counts) != {"train", "validation", "test"} or sum(map(len, by_split.values())) != len(set().union(*by_split.values())):
        raise ValueError("Study partitions are empty or family components overlap")
    write_json(output / "cohort.json", options)
    summary = {
        "candidate_chains": dict(counts),
        "family_components": {split: len(families) for split, families in by_split.items()},
        "cross_partition_family_components": 0,
        "attrition_chains": dict(attrition),
        "definition": "Connected components of RCSB 30% clusters, exact sequences, UniProt accessions and co-occurring annotated apo chains",
    }
    write_json(output / "cohort_summary.json", summary)
    return summary
