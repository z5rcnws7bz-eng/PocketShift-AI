"""Supplement the external CATH coverage screen with direct domain alignments."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from Bio.SeqUtils import seq3

from audit_overlap import PDBe, cohort_inputs, fetch
from prepare_new_cohort import (
    ARCHIVE, ROOT, WORK, align, coordinate_evidence, expanded_inputs, human_candidates, screen_graph, source_rows,
)
from pocketshift.families import read_json
from pocketshift.features import observed_atoms
from pocketshift.model import digest
from pocketshift.provenance import write_json
from pocketshift.strict_holdout import pair_key


def domain_records(anchors, coverage):
    archived = ARCHIVE / "development_domains.json"
    if archived.exists():
        return read_json(archived)
    records = []
    for row in anchors:
        apo = row["apo"].lower()
        available = [ROOT / f"build/{name}/cath/{apo}.json" for name in ("leakage", "expanded")]
        snapshot = next((path for path in available if path.is_file()), WORK / f"anchor_cath/{apo}.json")
        raw = fetch(f"{PDBe}/{apo}", snapshot)
        if hashlib.sha256(raw).hexdigest() != coverage[row["key"]]["response_sha256"]:
            raise ValueError(f"Development CATH data changed: {row['key']}")
        entry = read_json(snapshot)[apo]["CATH"]
        for code, domain in sorted(entry.items()):
            segments = {}
            for item in domain["mappings"]:
                if (item["chain_id"], item["struct_asym_id"]) == (row["chain"], row["label_chain"]):
                    segments.setdefault(item["domain"], []).append(
                        [item["start"]["residue_number"], item["end"]["residue_number"]]
                    )
            for name, bounds in sorted(segments.items()):
                records.append({
                    "anchor": row["key"], "partition": row["split"], "domain": name,
                    "superfamily": code, "segments": sorted(set(tuple(b) for b in bounds)),
                })
    return records


def write_domains(anchors, anchors_domains, *, export=False, work=WORK):
    files = work / "chains"
    files.mkdir(parents=True, exist_ok=True)
    by_anchor = {row["key"]: row for row in anchors}
    atoms = {}
    for index, domain in enumerate(anchors_domains, 1):
        anchor = domain["anchor"]
        row = by_anchor[anchor]
        if anchor not in atoms:
            atoms[anchor] = observed_atoms(ROOT / f"data/raw/study/{row['apo']}.cif.gz", row)
        positions, _, coordinates = atoms[anchor]
        selected = [(int(position), coord) for position, coord in zip(positions, coordinates, strict=True)
                    if any(start <= position + 1 <= end for start, end in domain["segments"])]
        domain["observed_residues"] = len(selected)
        domain["alignment_name"] = f"domain{index:03d}"
        if len(selected) < 20 or not export:
            continue
        with (files / f"{domain['alignment_name']}.pdb").open("w", encoding="ascii") as handle:
            for atom, (position, (x, y, z)) in enumerate(selected, 1):
                aa = seq3(row["sequence"][position]).upper()
                handle.write(
                    f"ATOM  {atom:5d}  CA  {aa} A{position+1:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n"
                )
            handle.write("END\n")
    write_json(work / "development_domains.json", anchors_domains)
    return {r["alignment_name"]: r for r in anchors_domains if r["observed_residues"] >= 20}


def domain_alignments(binary, candidates, domains, lengths, *, work=WORK, archive=ARCHIVE, workers=8):
    path = archive / "domain_alignments.csv.gz"
    if binary is None:
        with gzip.open(path, "rt", encoding="ascii") as handle:
            records = list(csv.DictReader(handle))
    else:
        target_path = work / "domains.txt"
        target_path.write_text("".join(name + "\n" for name in domains), encoding="ascii")

        def run(row):
            apo = row["apo"]
            result = subprocess.run(
                [str(binary), f"chains/{apo}.pdb", "-dir2", "chains/", target_path.name,
                 "-suffix", ".pdb", "-outfmt", "2", "-ter", "0"],
                cwd=work, check=True, capture_output=True, text=True, timeout=600,
            )
            if result.stderr:
                raise ValueError(f"Domain alignment error for {row['key']}: {result.stderr}")
            block = []
            for item in csv.DictReader(io.StringIO(result.stdout), delimiter="\t"):
                source = Path(item["#PDBchain1"].split(".pdb:")[0]).name
                name = Path(item["PDBchain2"].split(".pdb:")[0]).name
                if source != apo or (int(item["L1"]), int(item["L2"])) != (
                    lengths[row["key"]], domains[name]["observed_residues"]
                ):
                    raise ValueError(f"Domain alignment length mismatch for {source}/{name}")
                block.append({
                    "candidate": row["key"], "domain": name,
                    "candidate_tm": item["TM1"], "domain_tm": item["TM2"],
                    "aligned_residues": item["Lali"],
                })
            return block

        with ThreadPoolExecutor(max_workers=workers) as pool:
            records = [row for block in pool.map(run, candidates.values()) for row in block]
    actual = {(r["candidate"], r["domain"]) for r in records}
    if len(actual) != len(records) or actual != set(itertools.product(candidates, domains)):
        raise ValueError("Development-domain alignment table is incomplete")
    if any(not 0 <= float(r["domain_tm"]) <= 1 for r in records):
        raise ValueError("Invalid domain-normalized TM-score")
    records.sort(key=lambda r: (r["candidate"], r["domain"]))
    csv_text = io.StringIO(newline="")
    writer = csv.DictWriter(csv_text, fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    (work / "domain_alignments.csv.gz").write_bytes(gzip.compress(csv_text.getvalue().encode("ascii"), mtime=0))
    return records


def relatedness(pairs, domain_pairs, domains, lengths, candidates, cutoff):
    adjusted = dict(pairs)
    domain_flags = Counter()
    for row in domain_pairs:
        if float(row["domain_tm"]) >= cutoff:
            candidate, anchor = row["candidate"], domains[row["domain"]]["anchor"]
            domain_flags[candidate] += 1
            adjusted[pair_key(candidate, anchor)] = (1, 1)
    shorter_flags = Counter()
    for (a, b), (x, y) in pairs.items():
        shorter_tm = x if lengths[a] < lengths[b] else y if lengths[b] < lengths[a] else max(x, y)
        if shorter_tm >= cutoff:
            adjusted[a, b] = (1, 1)
            if a in candidates and b not in candidates:
                shorter_flags[a] += 1
            if b in candidates and a not in candidates:
                shorter_flags[b] += 1

    return adjusted, domain_flags, shorter_flags


def screen(binary):
    original, _ = cohort_inputs(ROOT)
    expanded, anchors, plan, lock = expanded_inputs()
    sources = source_rows()
    metadata = human_candidates(sources, original + expanded)
    evidence = coordinate_evidence(metadata["rows"])
    valid = {key: value for key, value in evidence["domain_rows"].items() if "coordinate_error" not in value}
    candidates = {key: metadata["rows"][key] for key in valid}

    coverage = {}
    for file in ("results/overlap/cath_chain_domains.json", "results/expanded_controls/additional_cath.json"):
        coverage.update({row["key"]: row for row in read_json(ROOT / file)})
    combined = {row["key"]: coverage[row["key"]] for row in anchors} | valid
    lengths = {key: row["observed_residues"] for key, row in combined.items()}
    all_pairs = align(binary, candidates, anchors, combined)
    anchors_domains = write_domains(anchors, domain_records(anchors, coverage), export=binary is not None)
    domain_pairs = domain_alignments(binary, candidates, anchors_domains, lengths)
    cutoff = read_json(ROOT / "configs/strict_holdout.json")["minimum_bidirectional_tm_score"]
    adjusted, domain_flags, shorter_flags = relatedness(
        all_pairs, domain_pairs, anchors_domains, lengths, candidates, cutoff,
    )
    surviving = screen_graph(candidates, anchors, combined, adjusted, cutoff)
    if any(domain_flags[key] or shorter_flags[key] for key in surviving):
        raise ValueError("A retained chain matched a development chain or domain")

    dispositions = metadata["pre_structure_dispositions"].copy()
    for key in metadata["rows"]:
        if key not in valid:
            dispositions[key] = "invalid_observed_coordinates"
        elif key in surviving:
            dispositions[key] = "retained"
        else:
            dispositions[key] = "connected_to_development"
    counts = Counter()
    for key, row in sources.items():
        counts[row["source"], "source_chain"] += 1
        counts[row["source"], "eligible_metadata"] += key in metadata["rows"]
        counts[row["source"], "valid_coordinates"] += key in valid
        counts[row["source"], "adequate_published_cath"] += key in valid and (
            100 * valid[key]["classified_observed_residues"] >= 70 * valid[key]["observed_residues"]
        )
        counts[row["source"], "retained"] += key in surviving
    summary = {
        "sources": {source: {stage: counts[source, stage] for stage in (
            "source_chain", "eligible_metadata", "valid_coordinates", "adequate_published_cath", "retained")}
            for source in sorted({r["source"] for r in sources.values()})},
        "anchor_counts": dict(Counter(row["split"] for row in anchors)),
        "anchor_domains_aligned": len(anchors_domains),
        "all_candidate_development_domain_pairs": len(domain_pairs),
        "retained_development_pairs": len(surviving) * len(anchors),
        "retained_development_domain_pairs": len(surviving) * len(anchors_domains),
        "domain_flags_by_candidate": dict(domain_flags),
        "short_chain_flags_by_candidate": dict(shorter_flags),
        "cross_links_in_retained": 0,
        "retained_keys": sorted(surviving),
        "retained_components": len({row["family"] for row in surviving.values()}),
        "new_pairs_sha256": digest(WORK / "new_structural_pairs.csv.gz"),
        "domain_pairs_sha256": digest(WORK / "domain_alignments.csv.gz"),
        "expanded_cohort_sha256": plan["expanded_cohort_sha256"],
        "model_sha256": lock["fit"]["full_pool"]["models_sha256"],
    }
    write_json(WORK / "screening_summary.json", summary)
    write_json(WORK / "screening_membership.json", dispositions)
    write_json(WORK / "cohort.json", list(surviving.values()))
    print(summary, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--usalign", type=Path)
    args = parser.parse_args()
    screen(args.usalign.resolve() if args.usalign else None)


if __name__ == "__main__":
    main()
