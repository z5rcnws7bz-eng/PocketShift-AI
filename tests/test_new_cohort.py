import csv
import gzip
import hashlib
import json
from collections import Counter
from itertools import groupby, product
from pathlib import Path
from statistics import mean

import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
EXTERNAL = RESULTS / "new_cohort"


def read(path):
    content = path.read_bytes()
    return gzip.decompress(content) if path.suffix == ".gz" else content


def test_external_chains_are_disjoint_and_below_both_alignment_cutoffs():
    external = json.loads(read(EXTERNAL / "cohort.json"))
    expanded = json.loads(read(RESULTS / "expanded_controls/cohort.json.gz"))
    original = json.loads(read(RESULTS / "study/cohort.json.gz"))
    anchors = {row["key"]: row["split"] for row in expanded if row["split"] != "test"}
    candidates = {row["key"] for row in external}
    assert len(candidates) == 9
    assert Counter(anchors.values()) == {"train": 67, "validation": 21}
    assert all(row["taxonomy"] == [9606] and len(row["uniprot"]) == 1 for row in external)
    assert {row["apo"] for row in external}.isdisjoint(row["apo"] for row in original + expanded)
    assert {u for row in external for u in row["uniprot"]}.isdisjoint(
        u for row in original + expanded for u in row["uniprot"]
    )

    domain_rows = json.loads(read(EXTERNAL / "candidate_evidence.json"))["domain_rows"]
    for relative in ("overlap/cath_chain_domains.json", "expanded_controls/additional_cath.json"):
        domain_rows.update({row["key"]: row for row in json.loads(read(RESULTS / relative))})
    whole_pairs = set()
    for row in csv.DictReader(read(EXTERNAL / "new_structural_pairs.csv.gz").decode().splitlines()):
        a, b = row["chain_a"], row["chain_b"]
        if not ((a in candidates and b in anchors) or (b in candidates and a in anchors)):
            continue
        length_a, length_b = (domain_rows[key]["observed_residues"] for key in (a, b))
        scores = (float(row["tm_a"]), float(row["tm_b"]))
        shortest_score = max(scores) if length_a == length_b else scores[int(length_b < length_a)]
        assert shortest_score < 0.5
        whole_pairs.add((a, b) if a in candidates else (b, a))
    assert whole_pairs == set(product(candidates, anchors))

    domains = {
        row["alignment_name"] for row in json.loads(read(EXTERNAL / "development_domains.json"))
        if row["anchor"] in anchors and row["observed_residues"] >= 20
    }
    assert len(domains) == 129
    domain_pairs = set()
    for row in csv.DictReader(read(EXTERNAL / "domain_alignments.csv.gz").decode().splitlines()):
        if row["candidate"] in candidates:
            assert float(row["domain_tm"]) < 0.5
            domain_pairs.add((row["candidate"], row["domain"]))
    assert domain_pairs == set(product(candidates, domains))


def average_precision(labels, scores):
    ranked = sorted(zip(scores, labels, strict=True), reverse=True)
    positives = seen = correct = total = 0
    for _, tied in groupby(ranked, key=lambda row: row[0]):
        bucket = list(tied)
        positives = sum(label for _, label in bucket)
        seen += len(bucket)
        correct += positives
        total += positives * correct / seen
    return total / sum(labels)


def test_external_metrics_reproduce_from_locked_frozen_predictions():
    lock = json.loads(read(EXTERNAL / "evaluation_lock.json"))
    reference = json.loads(read(RESULTS / "expanded_controls/prediction_lock.json"))["fit"]["full_pool"]
    hashes = {
        "cohort_sha256": "cohort.json",
        "screen_sha256": "screening_summary.json",
        "frozen_models_sha256": "frozen_models.json.gz",
        "predictions_sha256": "predictions.json.gz",
    }
    for field, filename in hashes.items():
        assert hashlib.sha256(read(EXTERNAL / filename)).hexdigest() == lock[field]
    assert lock["frozen_models_sha256"] == reference["models_sha256"]
    assert lock["matches_archived_reference_parameters_and_scores"]

    predictions = json.loads(read(EXTERNAL / "predictions.json.gz"))
    mappings = json.loads(read(EXTERNAL / "label_mapping.json"))
    metrics = json.loads(read(EXTERNAL / "heldout_metrics.json"))["sources"]
    assert set(predictions) == set(mappings)
    for source, result in metrics.items():
        chains = {key: row for key, row in mappings.items() if row["source"] == source}
        assert len(chains) == result["evaluable_chains"]
        assert sum(sum(row["evaluation_labels"]) for row in chains.values()) == result["positive_residues"]
        model_aps = {}
        for model in ("full", "static_geometry"):
            aps = []
            for key, mapping in chains.items():
                archived = predictions[key]
                score_by_position = dict(zip(archived["author_residues"], archived["scores"][model], strict=True))
                scores = [score_by_position[str(n)] for n in mapping["evaluation_author_numbers"]]
                aps.append(average_precision(mapping["evaluation_labels"], scores))
            model_aps[model] = mean(aps)
            assert model_aps[model] == pytest.approx(result["models"][model]["average_precision"])
        assert model_aps["full"] - model_aps["static_geometry"] == pytest.approx(
            result["full_minus_static"]["difference"]
        )
    assert metrics["set_a"]["components"] == 3
    assert metrics["sets_bc"]["components"] == 1
    assert metrics["sets_bc"]["full_minus_static"]["ci_95"] is None
