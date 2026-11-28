"""Audit CryptoBench apo chains against a dated RCSB sequence-cluster snapshot."""
import hashlib
import json
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import sleep
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import urlopen

from pocketshift.provenance import verify_file, write_json

CLUSTERS_URL = "https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-30.txt"
CLUSTERS_SHA = "4ab36a4fecbcc93f52e65f14d0683cd9b8c0a47aec96f51f9ff6852576209d93"
METADATA_URL = "https://data.rcsb.org/graphql"
ENTITY_FIELDS = """
  rcsb_id
  rcsb_polymer_entity_container_identifiers { auth_asym_ids asym_ids uniprot_ids }
  polymer_entity_instances { rcsb_polymer_entity_instance_container_identifiers { auth_asym_id asym_id } }
  rcsb_entity_source_organism { ncbi_taxonomy_id }
  entity_poly { pdbx_seq_one_letter_code_can }
"""


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def metadata_batch(ids: list[str]) -> list[dict]:
    query = "{ entries(entry_ids:" + json.dumps(ids) + ") { rcsb_id polymer_entities {" + ENTITY_FIELDS + "} } }"
    url = METADATA_URL + "?" + urlencode({"query": query})
    for attempt in range(4):
        try:
            with urlopen(url, timeout=40) as response:
                data = json.load(response)
            break
        except (URLError, TimeoutError):
            if attempt == 3:
                raise
            sleep(2 ** attempt)
    if data.get("errors"):
        raise ValueError(f"RCSB entity query failed: {data['errors']}")
    return data["data"]["entries"]


def build_snapshot(root: Path) -> dict:
    annotation_root = root / "data/raw/cryptobench"
    folds = read_json(annotation_root / "folds.json")
    annotations = read_json(annotation_root / "dataset.json")
    membership = {apo.upper(): fold for fold, ids in folds.items() for apo in ids}
    if len(membership) != len(annotations) or len(membership) != sum(map(len, folds.values())):
        raise ValueError("Invalid official apo membership")
    raw = root / "data/raw/families"
    raw.mkdir(parents=True, exist_ok=True)
    metadata_path = raw / "entities-with-instances.json"
    cluster_path = raw / "clusters-by-entity-30.txt"
    if not cluster_path.exists():
        temporary = cluster_path.with_suffix(".part")
        with urlopen(CLUSTERS_URL, timeout=60) as response:
            temporary.write_bytes(response.read())
        verify_file(temporary, CLUSTERS_SHA)
        temporary.replace(cluster_path)
    verify_file(cluster_path, CLUSTERS_SHA)
    if not metadata_path.exists():
        ids = sorted(membership)
        batches = [ids[i:i + 35] for i in range(0, len(ids), 35)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            entries = [entry for batch in pool.map(metadata_batch, batches) for entry in batch if entry]
        write_json(metadata_path, {entry["rcsb_id"]: entry["polymer_entities"] for entry in entries})
    metadata = read_json(metadata_path)

    entities = {}
    ambiguous = []
    for apo, pairs in sorted(annotations.items()):
        apo = apo.upper()
        instance_index = defaultdict(list)
        for entity in metadata.get(apo, []) or []:
            for instance in entity.get("polymer_entity_instances") or []:
                ids = instance["rcsb_polymer_entity_instance_container_identifiers"]
                instance_index[ids["auth_asym_id"]].append((entity, ids["asym_id"]))
        annotation_chains = set()
        for pair in pairs:
            value = pair["apo_chain"]
            annotation_chains.update([value] if value in instance_index else value.split("-"))

        for chain in sorted(annotation_chains):
            matches = instance_index[chain]
            key = f"{apo}:{chain}"
            if len(matches) != 1:
                ambiguous.append(key)
                continue
            item, label_chain = matches[0]
            ids = item["rcsb_polymer_entity_container_identifiers"]
            taxonomy = sorted({
                row["ncbi_taxonomy_id"] for row in (item.get("rcsb_entity_source_organism") or [])
                if row.get("ncbi_taxonomy_id") is not None
            })
            sequence = (item.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or ""
            entities[key] = {
                "apo": apo, "chain": chain, "label_chain": label_chain, "entity": item["rcsb_id"],
                "fold": membership[apo], "taxonomy": taxonomy,
                "uniprot": sorted(ids.get("uniprot_ids") or []),
                "sequence": "".join(sequence.split()),
            }

    wanted = {item["entity"] for item in entities.values()}
    clusters = {}
    with cluster_path.open(encoding="utf-8") as source:
        for row in source:
            members = row.split()
            present = wanted.intersection(members)
            if present:
                cluster = min(members)
                if clusters.keys() & present:
                    raise ValueError("An entity is present in more than one RCSB cluster")
                clusters.update(dict.fromkeys(present, cluster))

    for item in entities.values():
        item["cluster"] = clusters.get(item["entity"])
        sequence = item.pop("sequence")
        item["sequence_sha256"] = hashlib.sha256(sequence.encode()).hexdigest() if sequence else None
        if item["taxonomy"] == [9606] and len(item["uniprot"]) == 1:
            item["sequence"] = sequence
    return {
        "entities": entities,
        "benchmark_apo_structures": len(annotations),
        "ambiguous_or_missing_chain_maps": len(ambiguous),
        "cluster_snapshot": {"url": CLUSTERS_URL, "sha256": CLUSTERS_SHA, "last_modified_date": "2026-11-21"},
        "entity_metadata": {"url": METADATA_URL, "sha256": hashlib.sha256(metadata_path.read_bytes()).hexdigest()},
    }


def audit_families(root: Path) -> dict:
    snapshot_path = root / "data/manifests/rcsb_family_snapshot.json"
    snapshot = read_json(snapshot_path) if snapshot_path.is_file() else build_snapshot(root)
    entities = snapshot["entities"]
    cluster_folds = defaultdict(set)
    fold_chains = Counter()
    human_chains = Counter()
    exact_sequence_folds = defaultdict(set)
    for item in entities.values():
        if item["cluster"]:
            cluster_folds[item["cluster"]].add(item["fold"])
            fold_chains[item["fold"]] += 1
            if "sequence" in item:
                human_chains[item["fold"]] += 1
        if item["sequence_sha256"]:
            exact_sequence_folds[item["sequence_sha256"]].add(item["fold"])
    cross = [folds for folds in cluster_folds.values() if len(folds) > 1]
    output = root / "build/study"
    write_json(output / "entity_map.json", entities)
    summary = {
        "benchmark_apo_structures": snapshot["benchmark_apo_structures"],
        "annotated_apo_chains": len(entities) + snapshot["ambiguous_or_missing_chain_maps"],
        "mapped_apo_chains": len(entities),
        "ambiguous_or_missing_chain_maps": snapshot["ambiguous_or_missing_chain_maps"],
        "chains_without_30pct_cluster": sum(not item["cluster"] for item in entities.values()),
        "mapped_chains_per_official_fold": dict(fold_chains),
        "human_single_uniprot_clustered_chains_per_official_fold": dict(human_chains),
        "distinct_rcsb_30pct_clusters": len(cluster_folds),
        "clusters_crossing_official_folds": len(cross),
        "clusters_crossing_official_test_and_development": sum("test" in folds for folds in cross),
        "exact_sequences_crossing_official_folds": sum(len(folds) > 1 for folds in exact_sequence_folds.values()),
        "sequence_family_definition": "RCSB entity-level 30% sequence identity cluster snapshot",
        "structural_homology_audited": False,
        "cluster_snapshot": snapshot["cluster_snapshot"],
        "entity_metadata": snapshot["entity_metadata"],
    }
    write_json(output / "family_audit.json", summary)
    return summary
