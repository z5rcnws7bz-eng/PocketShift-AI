"""Verify and lock the frozen fit, then score the two external outcome strata."""
import argparse
import gzip
import json
from pathlib import Path

import gemmi
import numpy as np
from Bio.Align import PairwiseAligner
from scipy.spatial.distance import cdist

from evaluate_new_cohort import canonical, cohort_features, evaluate, frozen_models, hash_bytes, predict
from pocketshift.families import read_json
from pocketshift.features import observed_atoms
from pocketshift.model import digest
from pocketshift.provenance import write_json
from pocketshift.study_data import download
from prepare_expanded_external_human import cryptobank_release
from prepare_new_cohort import expanded_inputs
from screen_expanded_external_human import ARCHIVE, ROOT, WORK


def cryptobank_contacts(sources, release_path):
    filename = "cryptobank_apo_contacts.json"
    archived = ARCHIVE / filename
    if archived.is_file():
        contacts = read_json(archived)
    elif sources:
        table = cryptobank_release(release_path)
        contacts = {}
        for key, source in sources.items():
            record = table.iloc[source["source_ordinal"]]
            if (
                record["structureId_apo"] != key.replace(":", "_")
                or record["structureId"] != f"{source['holo_pdb']}_{source['holo_chain']}"
                or record["ligandId"] != source["ligand"]
                or record["resid"] != source["ligand_author_id"]
                or record["selected_score"] != source["source_score"]
            ):
                raise ValueError(f"CryptoBank ordinal and metadata differ: {key}")
            contacts[key] = json.loads(record["apo_lig_seq"])
    else:
        contacts = {}
    if set(contacts) != sources.keys():
        raise ValueError("The CryptoBank apo annotation archive differs from the locked cohort")
    write_json(WORK / filename, contacts)
    return contacts


def aligned_indices(apo, holo):
    if apo == holo:
        return {i: i for i in range(len(apo))}
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-2,
                             open_gap_score=-8, extend_gap_score=-0.4)
    hits = iter(aligner.align(apo, holo))
    best = next(hits)
    if next(hits, None) is not None:
        return {}
    paired = [(i, j) for i, j in zip(*best.indices, strict=True) if i >= 0 and j >= 0]
    matched = {int(i): int(j) for i, j in paired if apo[i] == holo[j]}
    if len(paired) < 0.8 * max(len(apo), len(holo)) or len(matched) < 0.95 * len(paired):
        return {}
    return matched


def ligand_contacts(path, chain, ligand):
    """Get holo or apo residue positions within 5 Å of the specified CCD."""
    block = gemmi.cif.read(str(path)).sole_block()
    fields = ("label_asym_id", "label_seq_id", "label_comp_id", "type_symbol",
              "pdbx_PDB_model_num", "occupancy", "Cartn_x", "Cartn_y", "Cartn_z")
    residues, protein_atoms, ligands = [], [], {}
    for atom in block.find("_atom_site.", list(fields)):
        asym, seq, comp, element, model, occ, x, y, z = (atom.str(i) for i in range(len(fields)))
        if model != "1" or element in ("H", "D") or float(occ) <= 0:
            continue
        if asym == chain and seq:
            residues.append(int(seq) - 1)
            protein_atoms.append((float(x), float(y), float(z)))
        if comp == ligand and not seq:
            ligands.setdefault(asym, []).append((float(x), float(y), float(z)))
    if not ligands or not protein_atoms:
        return []
    positions = np.array(residues)
    return [
        set(positions[np.any(cdist(protein_atoms, atoms, metric="sqeuclidean") <= 25, axis=1)])
        for _, atoms in sorted(ligands.items())
    ]


def mapper(contacts, holo_manifest):
    def map_chain(row, score, feature, source):
        key, group = row["key"], row["source"]
        authors = score["author_residues"]
        seq = feature["seq"].tolist()
        record = {"source": group, "observed_apo_residues": len(seq)}

        def excluded(reason):
            return None, None, {**record, "exclusion": reason}

        if group == "cryptobank":
            source_positive = contacts[key]
            positives = {
                idx for idx, (author, position) in enumerate(zip(authors, seq, strict=True))
                if author in source_positive
                and gemmi.find_tabulated_residue(source_positive[author]).one_letter_code.upper()
                == row["sequence"][position]
            }
            eligible = list(range(len(seq)))
            positive_count = len(source_positive)
        else:
            holo = source["holo_construct"]
            correspondence = aligned_indices(row["sequence"], holo["sequence"])
            if not correspondence:
                return excluded("constructs_not_unambiguously_aligned")
            path = WORK / "holo_coordinates" / f"{holo['apo']}.cif.gz"
            expected = holo_manifest.get(holo["apo"])
            holo_manifest[holo["apo"]] = download(
                f"https://files.rcsb.org/download/{holo['apo']}.cif.gz", path, expected,
            )
            holo_pos, _, _ = observed_atoms(path, holo)
            observed = set(holo_pos)
            candidates = [sites & observed for sites in ligand_contacts(path, holo["label_chain"], source["ligand"])]
            if not candidates:
                return excluded("no_observed_holo_ligand")
            pocket = max(candidates, key=len)
            if any(other != pocket and len(other) == len(pocket) for other in candidates):
                return excluded("ambiguous_holo_ligand_copy")
            positive_count = len(pocket)
            eligible = [i for i, pos in enumerate(seq) if correspondence.get(pos) in observed]
            positives = {i for i in eligible if correspondence[seq[i]] in pocket}
            if len(positives) < 0.8 * positive_count:
                return excluded("insufficient_apo_contact_coverage")
            apo = ROOT / "data/raw/study" / f"{row['apo']}.cif.gz"
            local_sites = ligand_contacts(apo, row["label_chain"], source["ligand"])
            if any({seq[i] for i in positives} & site for site in local_sites):
                return excluded("same_ligand_contacts_apo_site")

        record["source_positive_residues"] = positive_count
        if len(positives) < 3 or len(eligible) <= len(positives):
            return excluded("insufficient_mapped_positive_or_comparison_residues")
        truth = np.array([int(i in positives) for i in eligible])
        return np.array(eligible), truth, {
            **record, "evaluated_residues": len(truth),
            "evaluated_positive_residues": int(truth.sum()),
            "evaluation_author_numbers": [authors[i] for i in eligible],
            "evaluation_labels": truth.tolist(),
        }
    return map_chain


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cryptobank-release", type=Path, default=WORK / "cryptobank.zip")
    parser.add_argument("--lock-only", action="store_true")
    args = parser.parse_args()
    cohort_path = WORK / "cohort.json"
    screen_path = WORK / "screening_summary.json"
    manifest_path = WORK / "candidate_manifest.json"
    cohort = read_json(cohort_path)
    screen = read_json(screen_path)
    if (sorted(row["key"] for row in cohort) != screen["retained_keys"]
            or digest(manifest_path) != screen["candidate_manifest_sha256"]
            or screen["retained_cross_links"] != 0 or not cohort):
        raise ValueError("The expanded external cohort must pass the structural screen before inference")

    _, _, plan, old_lock = expanded_inputs()
    models = frozen_models(plan, old_lock)
    rows = cohort_features(cohort, WORK)
    predictions = predict(rows, models)
    score_bytes = canonical(predictions)
    lock = {
        "cohort_sha256": digest(cohort_path),
        "screen_sha256": digest(screen_path),
        "candidate_manifest_sha256": digest(manifest_path),
        "frozen_models_sha256": hash_bytes(canonical(models)),
        "predictions_sha256": hash_bytes(score_bytes),
        "matches_archived_reference_parameters_and_scores": True,
    }
    (WORK / "predictions.json.gz").write_bytes(gzip.compress(score_bytes, mtime=0))
    write_json(WORK / "evaluation_lock.json", lock)
    print("Locked new apo-only predictions", lock, flush=True)
    if args.lock_only:
        return

    pair_manifest = read_json(manifest_path)["source_pairs"]
    sources = {key: pair_manifest[key] for key in predictions}
    contacts = cryptobank_contacts({k: v for k, v in sources.items() if v["source"] == "cryptobank"},
                                   args.cryptobank_release)
    holo_lock_path = ARCHIVE / "holo_coordinate_hashes.json"
    holo_hashes = read_json(holo_lock_path) if holo_lock_path.is_file() else {}
    evaluate(
        rows, predictions, lock, work=WORK, sources=sources, mapper=mapper(contacts, holo_hashes),
        source_groups=("cryptobank", "d3pm"),
    )
    write_json(WORK / holo_lock_path.name, holo_hashes)


if __name__ == "__main__":
    main()
