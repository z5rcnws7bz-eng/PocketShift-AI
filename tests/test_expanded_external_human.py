import csv
import gzip
import hashlib
import json
from itertools import product
from pathlib import Path
from statistics import mean

import pytest

RESULTS = Path(__file__).resolve().parents[1] / "results"
OUT = RESULTS / "expanded_external_human"


def record(path):
    return json.loads(path.read_bytes())


def rows(path):
    with gzip.open(path, "rt", encoding="ascii") as handle:
        yield from csv.DictReader(handle)


def test_expanded_external_screen_represents_distinct_new_components():
    external = record(OUT / "cohort.json")
    expanded = json.loads(gzip.decompress((RESULTS / "expanded_controls/cohort.json.gz").read_bytes()))
    prior = record(RESULTS / "new_cohort/cohort.json")
    development = [row for row in expanded if row["split"] in {"train", "validation"}]
    anchors = {row["key"] for row in development + prior}
    assert len(development) == 88
    assert len({row["family"] for row in external}) == len(external) == 25
    assert all(row["taxonomy"] == [9606] and len(row["uniprot"]) == 1 for row in external)
    for field in ("apo", "sequence_sha256", "cluster"):
        assert {row[field] for row in external}.isdisjoint(row[field] for row in development + prior)

    lengths = record(OUT / "candidate_evidence.json")["domain_rows"]
    for filename in ("overlap/cath_chain_domains.json", "expanded_controls/additional_cath.json"):
        lengths.update({row["key"]: row for row in record(RESULTS / filename)})
    lengths.update(record(RESULTS / "new_cohort/candidate_evidence.json")["domain_rows"])
    selected = {row["key"] for row in external}
    observed = set()
    for pair in rows(OUT / "new_structural_pairs.csv.gz"):
        a, b = pair["chain_a"], pair["chain_b"]
        if (a in selected and b in anchors) or (b in selected and a in anchors):
            la, lb = lengths[a]["observed_residues"], lengths[b]["observed_residues"]
            ta, tb = float(pair["tm_a"]), float(pair["tm_b"])
            assert (ta if la < lb else tb if lb < la else max(ta, tb)) < 0.50
            assert lengths[a]["superfamilies"].keys().isdisjoint(lengths[b]["superfamilies"])
            observed.add((a, b) if a in selected else (b, a))
    assert observed == set(product(selected, anchors))

    domains = {row["alignment_name"] for row in record(OUT / "development_domains.json")
               if row["observed_residues"] >= 20}
    observed = set()
    for row in rows(OUT / "domain_alignments.csv.gz"):
        if row["candidate"] in selected:
            assert float(row["domain_tm"]) < 0.50
            observed.add((row["candidate"], row["domain"]))
    assert len(domains) == 129
    assert observed == set(product(selected, domains))


def test_expanded_external_metrics_match_the_locked_cohort_and_frozen_fit():
    lock = record(OUT / "evaluation_lock.json")
    models = record(RESULTS / "expanded_controls/prediction_lock.json")["fit"]["full_pool"]
    assert lock["frozen_models_sha256"] == models["models_sha256"]
    assert lock["matches_archived_reference_parameters_and_scores"]
    for name, file in (("cohort", "cohort.json"), ("screen", "screening_summary.json"),
                       ("candidate_manifest", "candidate_manifest.json"), ("predictions", "predictions.json.gz")):
        data = (OUT / file).read_bytes()
        if file.endswith(".gz"):
            data = gzip.decompress(data)
        assert hashlib.sha256(data).hexdigest() == lock[f"{name}_sha256"]
    metrics = record(OUT / "heldout_metrics.json")["sources"]
    by_chain = record(OUT / "per_protein_metrics.json")
    labels = record(OUT / "label_mapping.json")
    for source, result in metrics.items():
        members = [key for key, row in labels.items() if row["source"] == source and "exclusion" not in row]
        assert len(members) == result["evaluable_chains"] == result["components"]
        assert sum(sum(labels[key]["evaluation_labels"]) for key in members) == result["positive_residues"]
        for model in ("full", "static_geometry"):
            assert mean(by_chain[key][model]["average_precision"] for key in members) == pytest.approx(
                result["models"][model]["average_precision"]
            )
