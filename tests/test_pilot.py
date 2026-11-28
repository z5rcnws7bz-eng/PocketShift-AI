import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from pocketshift.benchmark import FOLDS, audit_benchmark
from pocketshift.provenance import fetch, verify_file, write_json
from pocketshift.structure import superimpose


def test_checksum_rejects_modified_inputs_and_fetch_preserves_them(tmp_path):
    source = tmp_path / "source.txt"
    source.write_bytes(b"original")
    expected = hashlib.sha256(source.read_bytes()).hexdigest()
    config = tmp_path / "configs/sources.json"
    write_json(config, {"sample": {
        "project": "fixture", "license": "fixture", "files": {
            "source.txt": {"url": source.as_uri(), "sha256": expected},
        },
    }})
    raw = tmp_path / "raw"
    path = raw / "sample/source.txt"
    assert fetch(tmp_path, raw)["sample/source.txt"]["bytes"] == 8
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        fetch(tmp_path, raw)
    assert path.read_bytes() == b"changed"
    verify_file(source, expected)


def test_benchmark_preserves_official_membership_and_reports_holo_overlap(tmp_path):
    folds = {fold: [] for fold in FOLDS}
    folds["train-0"] = ["1abc"]
    folds["test"] = ["2abc"]
    annotations = {
        "1abc": [{"holo_pdb_id": "3abc", "uniprot_id": "P1", "apo_chain": "A", "holo_chain": "B"}],
        "2abc": [{"holo_pdb_id": "3abc", "uniprot_id": "P2", "apo_chain": "A", "holo_chain": "C"}],
    }
    write_json(tmp_path / "dataset.json", annotations)
    write_json(tmp_path / "folds.json", folds)
    output = audit_benchmark(tmp_path)
    assert output["cross_partition_holo_pdb_ids"] == {"3abc": ["test", "train-0"]}
    assert output["cross_partition_holo_author_chains"] == {}
    assert output["cross_partition_uniprot_ids"] == {}
    assert output["held_out_residue_labels_evaluated"] is False
    folds["test"].append("1abc")
    write_json(tmp_path / "folds.json", folds)
    with pytest.raises(ValueError, match="exactly once"):
        audit_benchmark(tmp_path)


def test_superposition_recovers_rigid_transform_and_rejects_reflection():
    reference = np.array([[0, 0, 0], [0, 2, 0], [1, 0, 0], [0, 1, 3]], dtype=float)
    transform = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    mobile = reference @ transform + np.array([3, 4, 5])
    np.testing.assert_allclose(superimpose(reference, mobile), reference, atol=1e-12)
    reflection = reference * [-1, 1, 1]
    assert np.linalg.norm(superimpose(reference, reflection) - reference) > 0.1


def test_superposition_rejects_insufficient_and_nonfinite_coordinates():
    with pytest.raises(ValueError, match="at least three finite"):
        superimpose(np.zeros((2, 3)), np.zeros((2, 3)))
    with pytest.raises(ValueError, match="non-collinear"):
        superimpose(np.zeros((4, 3)), np.zeros((4, 3)))


def test_published_pilot_artifacts_match_regenerated_results(tmp_path):
    from pocketshift.structure import analyze_bace1

    root = Path(__file__).resolve().parents[1]
    raw = root / "data/raw"
    if not raw.exists():
        pytest.skip("Pilot inputs are downloaded by make data")
    actual_audit = audit_benchmark(raw / "cryptobench")
    expected_audit = json.loads((root / "results/pilot/cryptobench_audit.json").read_text())
    assert actual_audit == expected_audit
    case = json.loads((root / "results/pilot/bace1_summary.json").read_text())
    assert case["matched_alpha_carbons"] == 375
    assert case["crypticity_assessed"] is False
    actual_case = analyze_bace1(raw / "rcsb", tmp_path)
    assert actual_case == case
    assert (tmp_path / "bace1_residue_displacement.csv").read_text() == (
        root / "results/pilot/bace1_residue_displacement.csv"
    ).read_text()
