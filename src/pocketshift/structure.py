"""Read deposited human BACE1 structures and compare matched C-alpha atoms."""
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict


@dataclass(frozen=True)
class AlphaCarbon:
    residue: str
    author_number: str
    insertion_code: str
    alternate_location: str
    occupancy: float
    xyz: tuple[float, float, float]


def _rows(cif: dict, category: str, columns: str):
    return zip(*(cif[f"_{category}.{column}"] for column in columns.split()), strict=True)


def read_bace1_chain(path: Path, accession: str) -> tuple[dict, dict, dict]:
    cif = MMCIF2Dict(str(path))
    if cif["_entry.id"] != [accession] or cif["_struct_ref.pdbx_db_accession"] != ["P56817"]:
        raise ValueError(f"Unexpected structure or UniProt reference in {path}")

    scheme = {}
    for asym, entity, author_chain, position, monomer in _rows(
        cif, "pdbx_poly_seq_scheme", "asym_id entity_id pdb_strand_id seq_id mon_id"
    ):
        if (asym, entity, author_chain) == ("A", "1", "A"):
            position = int(position)
            if position in scheme:
                raise ValueError(f"Duplicate construct position {position} in {path}")
            scheme[position] = monomer

    candidates = {}
    for atom, asym, entity, chain, model, position, name, author_no, ins, alt, occ, x, y, z in _rows(
        cif, "atom_site",
        "label_atom_id label_asym_id label_entity_id auth_asym_id pdbx_PDB_model_num "
        "label_seq_id label_comp_id auth_seq_id pdbx_PDB_ins_code label_alt_id occupancy "
        "Cartn_x Cartn_y Cartn_z",
    ):
        if (atom, asym, entity, chain, model) != ("CA", "A", "1", "A", "1"):
            continue
        position = int(position)
        if scheme.get(position) != name:
            raise ValueError(f"C-alpha identity disagrees with construct position {position} in {path}")
        sample = AlphaCarbon(
            name, author_no, "" if ins in (".", "?") else ins,
            "" if alt in (".", "?") else alt,
            float(occ), (float(x), float(y), float(z)),
        )
        if not np.isfinite([sample.occupancy, *sample.xyz]).all() or not 0 < sample.occupancy <= 1:
            raise ValueError(f"Invalid C-alpha occupancy or coordinates in {path} at {position}")
        candidates.setdefault(position, []).append(sample)

    def preference(atom: AlphaCarbon):
        return -atom.occupancy, atom.alternate_location != "", atom.alternate_location

    selected = {}
    for position, atoms in candidates.items():
        if len({(a.author_number, a.insertion_code) for a in atoms}) != 1:
            raise ValueError(f"Ambiguous author numbering in {path} at {position}")
        if len({a.alternate_location for a in atoms}) != len(atoms):
            raise ValueError(f"Duplicate C-alpha location in {path} at {position}")
        selected[position] = min(atoms, key=preference)
    return scheme, selected, {
        "pdb_id": accession,
        "chain": "A",
        "resolution_angstrom": float(cif["_refine.ls_d_res_high"][0]),
        "construct_mutations": cif["_entity.pdbx_mutation"][cif["_entity.id"].index("1")],
        "construct_positions": len(scheme),
        "observed_alpha_carbons": len(selected),
        "missing_alpha_carbon_positions": sorted(scheme.keys() - selected.keys()),
        "positions_with_alternate_alpha_carbons": sum(len(atoms) > 1 for atoms in candidates.values()),
    }


def superimpose(reference: np.ndarray, mobile: np.ndarray) -> np.ndarray:
    """Fit a proper rotation and translation; the mobile array is not mutated."""
    if reference.shape != mobile.shape or reference.ndim != 2 or reference.shape[1] != 3:
        raise ValueError("Superposition requires two matching N×3 arrays")
    if len(reference) < 3 or not (np.isfinite(reference).all() and np.isfinite(mobile).all()):
        raise ValueError("Superposition requires at least three finite coordinates per structure")
    ref_center = reference.mean(axis=0)
    mob_center = mobile.mean(axis=0)
    covariance = (mobile - mob_center).T @ (reference - ref_center)
    u, singular, vt = np.linalg.svd(covariance)
    if singular[1] <= singular[0] * np.finfo(float).eps * 3:
        raise ValueError("Superposition requires non-collinear matched coordinates")
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return (mobile - mob_center) @ (u @ vt) + ref_center


def analyze_bace1(raw: Path, output: Path) -> dict:
    apo_scheme, apo, apo_metadata = read_bace1_chain(raw / "3TPJ.cif", "3TPJ")
    holo_scheme, holo, holo_metadata = read_bace1_chain(raw / "3TPP.cif", "3TPP")
    if apo_scheme != holo_scheme:
        raise ValueError("Construct residue mappings differ; review chain correspondence")
    positions = sorted(apo.keys() & holo.keys())
    for p in positions:
        if (apo[p].author_number, apo[p].insertion_code) != (holo[p].author_number, holo[p].insertion_code):
            raise ValueError(f"Construct position {p} has inconsistent author numbering")
    reference = np.array([apo[p].xyz for p in positions])
    mobile = np.array([holo[p].xyz for p in positions])
    aligned = superimpose(reference, mobile)
    distance = np.linalg.norm(reference - aligned, axis=1)
    output.mkdir(parents=True, exist_ok=True)
    with (output / "bace1_residue_displacement.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow([
            "label_seq_id", "auth_seq_id", "insertion_code", "residue", "apo_alt_id",
            "holo_alt_id", "displacement_angstrom", "apo_x", "apo_y", "apo_z",
            "aligned_holo_x", "aligned_holo_y", "aligned_holo_z",
        ])
        for p, delta, ref, fit in zip(positions, distance, reference, aligned, strict=True):
            writer.writerow([
                p, apo[p].author_number, apo[p].insertion_code, apo[p].residue,
                apo[p].alternate_location, holo[p].alternate_location,
                f"{delta:.6f}", *(f"{coord:.6f}" for coord in (*ref, *fit)),
            ])
    largest = int(np.argmax(distance))
    return {
        "apo": apo_metadata,
        "holo": holo_metadata,
        "matched_alpha_carbons": len(positions),
        "rmsd_angstrom": round(float(np.sqrt(np.mean(distance ** 2))), 6),
        "max_displacement_angstrom": round(float(distance[largest]), 6),
        "max_displacement_auth_seq_id": apo[positions[largest]].author_number,
        "max_displacement_residue": apo[positions[largest]].residue,
        "crypticity_assessed": False,
    }
