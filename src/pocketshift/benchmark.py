"""Audit the original CryptoBench partition without evaluating held-out labels."""
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

FOLDS = ("train-0", "train-1", "train-2", "train-3", "test")
PDB_ID = re.compile(r"[0-9][a-z0-9]{3}")


def audit_benchmark(raw: Path) -> dict:
    annotations = json.loads((raw / "dataset.json").read_text(encoding="utf-8"))
    folds = json.loads((raw / "folds.json").read_text(encoding="utf-8"))
    if set(folds) != set(FOLDS):
        raise ValueError("Unexpected keys in the official CryptoBench folds file")
    membership = Counter(pdb for ids in folds.values() for pdb in ids)
    if set(membership) != set(annotations) or any(n != 1 for n in membership.values()):
        raise ValueError("Apo IDs must appear exactly once across the official partitions")

    accessions = defaultdict(set)
    holo_membership = defaultdict(set)
    holo_chain_membership = defaultdict(set)
    apo_chain_fold = {}
    per_fold = {}
    for fold in FOLDS:
        ids = folds[fold]
        pairs = chains = 0
        for apo in ids:
            if not PDB_ID.fullmatch(apo) or not annotations[apo]:
                raise ValueError(f"Invalid or unannotated apo entry: {apo}")
            apo_chains = set()
            for pair in annotations[apo]:
                holo = pair["holo_pdb_id"]
                accession = pair["uniprot_id"]
                apo_chain = pair["apo_chain"]
                holo_chain = pair["holo_chain"]
                if not PDB_ID.fullmatch(holo) or not accession or not apo_chain or not holo_chain:
                    raise ValueError(f"Incomplete pair identifiers for apo {apo}")
                accessions[accession].add(fold)
                holo_membership[holo].add(fold)
                holo_chain_membership[f"{holo}:{holo_chain}"].add(fold)
                apo_chain_fold[f"{apo}:{apo_chain}"] = fold
                apo_chains.add(apo_chain)
            pairs += len(annotations[apo])
            chains += len(apo_chains)
        per_fold[fold] = {"apo_structures": len(ids), "apo_chains": chains, "pair_rows": pairs}

    def shared_ids(index):
        return {key: sorted(value) for key, value in index.items() if len(value) > 1}

    def shared_roles(apo_index, holo_index):
        return {
            key: {"apo_fold": apo_index[key], "holo_folds": sorted(holo_index[key])}
            for key in apo_index.keys() & holo_index.keys()
            if holo_index[key] - {apo_index[key]}
        }

    apo_fold = {pdb: fold for fold, ids in folds.items() for pdb in ids}
    return {
        "apo_structures": len(annotations),
        "unique_uniprot_ids": len(accessions),
        "unique_holo_structures": len(holo_membership),
        "partitions": per_fold,
        "cross_partition_uniprot_ids": shared_ids(accessions),
        "cross_partition_holo_pdb_ids": shared_ids(holo_membership),
        "cross_partition_apo_holo_role_overlap": shared_roles(apo_fold, holo_membership),
        "cross_partition_holo_author_chains": shared_ids(holo_chain_membership),
        "cross_partition_apo_holo_author_chain_overlap": shared_roles(
            apo_chain_fold, holo_chain_membership
        ),
        "bace1_uniprot_present_in": sorted(accessions.get("P56817", set())),
        "case_3tpj_in_official_apo_partition": apo_fold.get("3tpj"),
        "held_out_residue_labels_evaluated": False,
        "sequence_and_structure_family_independence_checked": False,
    }
