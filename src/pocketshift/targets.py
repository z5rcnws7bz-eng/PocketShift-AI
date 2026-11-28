"""Review public structure metadata for the named human disease candidates."""
from pathlib import Path

from pocketshift.families import metadata_batch, read_json
from pocketshift.provenance import write_json
from pocketshift.study_data import download


def target_context(root: Path):
    config = read_json(root / "configs/targets.json")
    output = root / "build/study"
    entities = read_json(output / "entity_map.json")
    entries = [entry for row in config.values() for entry in row["entries"]]
    raw = root / "data/raw/study/target_metadata"
    entity_path = raw / "entities.json"
    if not entity_path.exists():
        write_json(entity_path, {row["rcsb_id"]: row["polymer_entities"] for row in metadata_batch(entries)})
    pdb_entities = read_json(entity_path)
    result = {}
    for name, item in config.items():
        accession = item["accession"]
        structures = []
        for entry in item["entries"]:
            path = raw / f"{entry}.json"
            url = f"https://data.rcsb.org/rest/v1/core/entry/{entry}"
            download(url, path)
            metadata = read_json(path)
            matching = [
                row["rcsb_id"] for row in pdb_entities[entry]
                if accession in (row["rcsb_polymer_entity_container_identifiers"].get("uniprot_ids") or [])
            ]
            if not matching:
                raise ValueError(f"{entry} is missing the expected {accession} entity")
            structures.append({
                "entry": entry, "title": metadata["struct"]["title"],
                "resolution_angstrom": metadata["rcsb_entry_info"].get("resolution_combined"),
                "matching_entities": matching, "metadata_url": url,
            })
        result[name] = {
            "accession": accession, "role": item["role"], "structures": structures,
            "official_benchmark_folds": sorted({row["fold"] for row in entities.values() if accession in row["uniprot"]}),
            "independent_pocket_validation": False,
        }
    write_json(output / "target_context.json", result)
    return result
