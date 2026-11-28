"""Map original CryptoBench selections after the intended split is selected."""
from pathlib import Path

import numpy as np

from pocketshift.families import read_json
from pocketshift.provenance import write_json


def positive_author_ids(item, pairs):
    """Read annotated author IDs, allowing chain projection only for added training."""
    project = item.get("training_chain_projection", False)
    if project and item["split"] != "train":
        raise ValueError(f"Chain projection is restricted to expanded training: {item['key']}")
    selected = set()
    for pair in pairs:
        if not project and pair["apo_chain"] != item["chain"]:
            raise ValueError(f"Unexpected source chain for {item['key']}")
        for residue in pair["apo_pocket_selection"]:
            chain, author_id = residue.rsplit("_", 1)
            if chain == item["chain"]:
                selected.add(author_id)
            elif not project:
                raise ValueError(f"Unexpected pocket residue chain for {item['key']}")
    return selected


def get_labels(root: Path, splits: set[str]):
    output = root / "build/study"
    annotations = read_json(root / "data/raw/cryptobench/dataset.json")
    status = {r["key"] for r in read_json(output / "structure_status.json") if "observed" in r}
    labels = {}
    mapping = {}
    for item in read_json(output / "cohort.json"):
        if item["split"] not in splits or item["key"] not in status:
            continue
        selected = positive_author_ids(item, annotations[item["apo"].lower()])
        with np.load(output / f"structural/{item['apo']}.npz") as arrays:
            author = arrays["author"]
        observed_positive = np.isin(author, sorted(selected))
        labels[item["key"]] = observed_positive.astype(np.int8)
        matched = int(observed_positive.sum())
        mapping[item["key"]] = {
            "split": item["split"], "annotated_positives": len(selected),
            "matched_positives": matched, "unmatched_positives": len(selected) - matched,
            "comparison_residues": len(author) - matched,
            "evaluable_for_ap": 0 < matched < len(author),
        }
    return labels, mapping


def audit_development_labels(root: Path):
    labels, mapping = get_labels(root, {"train", "validation"})
    output = root / "build/study"
    np.savez_compressed(output / "development_labels.npz", **labels)
    write_json(output / "development_label_mapping.json", mapping)
    return mapping
