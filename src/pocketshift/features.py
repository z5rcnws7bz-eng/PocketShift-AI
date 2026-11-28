"""Generate matched apo-only residue features for preselected human chains."""
from pathlib import Path

import gemmi
import numpy as np
from scipy.linalg import eigh
from scipy.spatial.distance import cdist

from pocketshift.cohort import STANDARD
from pocketshift.families import read_json
from pocketshift.provenance import write_json

ATOM_COLUMNS = (
    "label_atom_id", "label_asym_id", "auth_asym_id", "label_seq_id", "auth_seq_id",
    "pdbx_PDB_ins_code", "label_comp_id", "pdbx_PDB_model_num", "label_alt_id",
    "occupancy", "Cartn_x", "Cartn_y", "Cartn_z",
)


def observed_atoms(path, item):
    by_position = {}
    block = gemmi.cif.read(str(path)).sole_block()
    if block.find_value("_entry.id").upper() != item["apo"]:
        raise ValueError(f"Incorrect entry in {path.name}")
    for row in block.find("_atom_site.", list(ATOM_COLUMNS)):
        atom, label_chain, author_chain, seq, author, ins, residue, model, alt, occ, x, y, z = (row.str(i) for i in range(len(ATOM_COLUMNS)))
        if (atom, label_chain, author_chain, model) != (
            "CA", item["label_chain"], item["chain"], "1"
        ):
            continue
        position = int(seq) - 1
        if not 0 <= position < len(item["sequence"]):
            raise ValueError(f"{item['key']} has a C-alpha outside its deposited sequence")
        if gemmi.find_tabulated_residue(residue).one_letter_code.upper() != item["sequence"][position]:
            continue
        coordinates = tuple(map(float, (x, y, z)))
        occupancy = float(occ)
        author = author + ins
        if not author or not 0 < occupancy <= 1 or not np.isfinite(coordinates).all():
            continue
        preference = (-occupancy, bool(alt), alt)
        current = by_position.get(position)
        if current and current[1] != author:
            raise ValueError(f"{item['key']} has an inconsistent author mapping at {position + 1}")
        if current is None or preference < current[0]:
            by_position[position] = (preference, author, coordinates)

    counts = {}
    for _, author, _ in by_position.values():
        counts[author] = counts.get(author, 0) + 1
    positions = sorted(position for position, (_, author, _) in by_position.items() if counts[author] == 1)
    if len(positions) < 20:
        raise ValueError(f"{item['key']} has fewer than 20 uniquely mapped C-alpha atoms")
    return (
        np.array(positions),
        np.array([by_position[p][1] for p in positions]),
        np.array([by_position[p][2] for p in positions]),
    )


def gaussian_network(distances, cutoff):
    adjacency = (distances > 0) & (distances <= cutoff)
    laplacian = np.diag(adjacency.sum(axis=1)) - adjacency.astype(float)
    eigenvalues, eigenvectors = eigh(laplacian, check_finite=False)
    positive = eigenvalues > 1e-8
    modes = eigenvectors[:, positive] ** 2
    inverse = 1 / eigenvalues[positive]
    contributions = modes * inverse
    fluctuations = contributions.sum(axis=1)
    soft_modes = contributions[:, :10].sum(axis=1)
    local_mean = np.where(adjacency, fluctuations, 0.0).sum(axis=1) / np.maximum(adjacency.sum(axis=1), 1)
    return np.column_stack((fluctuations, soft_modes, local_mean))


def compute_structure_features(coordinates, positions, config):
    distances = cdist(coordinates, coordinates)
    contacts = np.column_stack([
        ((distances > 0) & (distances <= radius)).sum(axis=1)
        for radius in config["static_radius_angstrom"]
    ])
    nonlocal_mask = np.abs(positions[:, None] - positions) > 3
    nonlocal_distances = np.where(nonlocal_mask, distances, np.inf)
    nearest = np.partition(nonlocal_distances, kth=4, axis=1)[:, :5]
    center = np.linalg.norm(coordinates - coordinates.mean(axis=0), axis=1)
    static = np.column_stack((contacts, center, nearest.min(axis=1), nearest.mean(axis=1)))
    gnm = np.column_stack([
        gaussian_network(distances, cutoff) for cutoff in config["network_cutoffs_angstrom"]
    ])
    return static, gnm


def prepare_structures(root: Path):
    output = root / "build/study"
    cohort = read_json(output / "cohort.json")
    config = read_json(root / "configs/study.json")
    features = output / "structural"
    features.mkdir(parents=True, exist_ok=True)
    status = []
    for item in cohort:
        try:
            positions, author_ids, coords = observed_atoms(
                root / f"data/raw/study/{item['apo']}.cif.gz", item
            )
        except ValueError as exc:
            status.append({"key": item["key"], "split": item["split"], "excluded": str(exc)})
            continue
        static, network = compute_structure_features(coords, positions, config)
        onehot = np.eye(len(STANDARD))[[STANDARD.index(item["sequence"][p]) for p in positions]]
        if not np.isfinite(np.column_stack((static, network))).all():
            raise ValueError(f"Nonfinite structural features for {item['key']}")
        np.savez_compressed(
            features / f"{item['apo']}.npz", seq=positions, author=author_ids,
            static=static, gnm=network, onehot=onehot,
        )
        status.append({
            "key": item["key"], "split": item["split"],
            "observed": len(positions), "construct": len(item["sequence"]),
        })
    write_json(output / "structure_status.json", status)
    return status


def embedding_file(output, item, revision):
    return output / "embedding" / revision / f"{item['sequence_sha256']}.npy"


def prepare_embeddings(root: Path):
    from pocketshift.study_data import acquire_esm

    output = root / "build/study"
    included = {row["key"] for row in read_json(output / "structure_status.json") if "observed" in row}
    items = [row for row in read_json(output / "cohort.json") if row["key"] in included]
    revision = read_json(root / "configs/study.json")["esm_revision"]
    cache = output / "embedding" / revision
    cache.mkdir(parents=True, exist_ok=True)
    model_dir = acquire_esm(root)
    device = "cpu"
    paths = [embedding_file(output, item, revision) for item in items]
    pending = [(item, path) for item, path in zip(items, paths, strict=True) if not path.is_file()]
    if pending:
        import torch
        from transformers import AutoModel, AutoTokenizer

        torch.set_num_threads(4)
        tokenizer = AutoTokenizer.from_pretrained(model_dir)
        model = AutoModel.from_pretrained(model_dir, add_pooling_layer=False).eval().to(device)
        with torch.inference_mode():
            for item, path in pending:
                tokens = tokenizer(item["sequence"], return_tensors="pt").to(device)
                values = model(**tokens).last_hidden_state[0, 1:-1].cpu().numpy()
                if values.shape != (len(item["sequence"]), 320) or not np.isfinite(values).all():
                    raise ValueError(f"Invalid ESM-2 embedding for {item['key']}")
                temporary = path.with_suffix(".tmp")
                with temporary.open("wb") as handle:
                    np.save(handle, values)
                temporary.replace(path)
    summary = {"chains": len(items), "dimensions": 320, "device": device, "dtype": "float32"}
    write_json(output / "embedding_summary.json", summary)
    return summary
