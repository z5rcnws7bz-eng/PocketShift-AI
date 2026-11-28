"""Audit structural relatedness and historical sequence exposure for the frozen human cohort."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import re
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import sleep
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq3

from pocketshift.families import read_json
from pocketshift.features import observed_atoms
from pocketshift.model import digest
from pocketshift.provenance import write_json
from pocketshift.study_data import acquire_coordinates

RELEASE = "2021_04"
USALIGN_COMMIT = "23f14ffcf8647f2dc1c0e01043db3a7f3a661c28"
PDBe = "https://www.ebi.ac.uk/pdbe/api/v2/mappings/cath"
UNISAVE = "https://rest.uniprot.org/unisave"


def fetch(url, path, *, missing_ok=False):
    if path.is_file():
        return path.read_bytes()
    for attempt in range(5):
        try:
            with urlopen(url, timeout=35) as response:
                data = response.read()
            break
        except (URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code == 404 and missing_ok:
                data = b""
                break
            if attempt == 4 or (isinstance(exc, HTTPError) and 400 <= exc.code < 500 and exc.code != 429):
                raise
            sleep(2 ** attempt)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return data


def cohort_inputs(root):
    published = root / "results/study"
    frozen = gzip.decompress((published / "cohort.json.gz").read_bytes())
    lock = read_json(published / "evaluation_lock.json")
    if hashlib.sha256(frozen).hexdigest() != lock["cohort_sha256"]:
        raise ValueError("Frozen cohort differs from the holdout lock")
    cohort = json.loads(frozen)
    if any(row["taxonomy"] != [9606] for row in cohort):
        raise ValueError("Expected the frozen human cohort")
    return cohort, lock


def chain_inputs(root, cohort, workspace):
    folder = workspace / "chains"
    folder.mkdir(parents=True, exist_ok=True)
    position_map = {}
    for row in cohort:
        positions, _, coordinates = observed_atoms(root / f"data/raw/study/{row['apo']}.cif.gz", row)
        position_map[row["key"]] = {int(p) + 1 for p in positions}
        with (folder / f"{row['apo']}.pdb").open("w", encoding="ascii") as handle:
            for atom, (position, (x, y, z)) in enumerate(zip(positions, coordinates, strict=True), 1):
                aa = seq3(row["sequence"][position]).upper()
                handle.write(
                    f"ATOM  {atom:5d}  CA  {aa} A{position + 1:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n"
                )
            handle.write("END\n")
    return position_map


def run_alignment(binary, workspace, item):
    entry = item["apo"]
    path = workspace / "alignments" / f"{entry}.tsv"
    result = subprocess.run(
        [binary, f"chains/{entry}.pdb", "-dir2", "chains/", "development.txt",
         "-suffix", ".pdb", "-outfmt", "2", "-ter", "0"],
        cwd=workspace, check=True, capture_output=True, text=True, timeout=180,
    )
    if result.stderr:
        raise ValueError(f"US-align reported an error for {entry}: {result.stderr}")
    path.write_text(result.stdout, encoding="ascii")


def parse_alignments(cohort, workspace, position_map):
    lookup = {row["apo"]: row for row in cohort}
    testing = [row for row in cohort if row["split"] == "test"]
    development = {row["apo"] for row in cohort if row["split"] != "test"}
    pairs = []
    for row in testing:
        compared = set()
        with (workspace / "alignments" / f"{row['apo']}.tsv").open(encoding="ascii") as handle:
            for record in csv.DictReader(handle, delimiter="\t"):
                source = Path(record["#PDBchain1"].split(".pdb:")[0]).name
                target = Path(record["PDBchain2"].split(".pdb:")[0]).name
                if source != row["apo"] or target not in development or target in compared:
                    raise ValueError(f"Unexpected or repeated alignment for {source}/{target}")
                compared.add(target)
                other = lookup[target]
                l_test, l_dev, l_aligned = (int(record[key]) for key in ("L1", "L2", "Lali"))
                if l_test != len(position_map[row["key"]]) or l_dev != len(position_map[other["key"]]):
                    raise ValueError(f"US-align chain lengths disagree with preprocessing for {source}/{target}")
                pairs.append({
                    "test": row["key"], "development": other["key"], "development_split": other["split"],
                    "tm_test": float(record["TM1"]), "tm_development": float(record["TM2"]),
                    "alignment_rmsd_angstrom": float(record["RMSD"]),
                    "aligned_identity": float(record["IDali"]), "length_test": l_test,
                    "length_development": l_dev, "aligned_residues": l_aligned,
                })
        if compared != development:
            raise ValueError(f"Missing cross-boundary comparisons for {row['key']}")
    return sorted(pairs, key=lambda row: (row["test"], row["development"]))


def cath_domains(item, positions, cache):
    apo = item["apo"].lower()
    path = cache / f"{apo}.json"
    data = fetch(f"{PDBe}/{apo}", path, missing_ok=True)
    block = json.loads(data).get(apo, {}).get("CATH", {}) if data else {}
    codes = defaultdict(set)
    for code, domain in block.items():
        if not re.fullmatch(r"\d+\.\d+\.\d+\.\d+", code):
            raise ValueError(f"Unrecognized CATH homologous superfamily {code!r}")
        for region in domain["mappings"]:
            if region["struct_asym_id"] == item["label_chain"] and region["chain_id"] == item["chain"]:
                start = region["start"]["residue_number"]
                end = region["end"]["residue_number"]
                codes[code].update(p for p in positions if start <= p <= end)
    mapped = {code: residues for code, residues in codes.items() if residues}
    return {
        "key": item["key"], "split": item["split"],
        "superfamilies": {code: len(residues) for code, residues in mapped.items()},
        "classified_observed_residues": len(set().union(*mapped.values())),
        "observed_residues": len(positions),
        "response_sha256": hashlib.sha256(data).hexdigest(),
        "entry_response": bool(data),
    }


def release_version(record):
    tag = record.split("/", 1)[0]
    if re.fullmatch(r"\d+(?:\.\d+)?", tag):
        return (0, 0)  # Legacy Swiss-Prot/TrEMBL release labels predate YYYY_NN.
    if not re.fullmatch(r"\d{4}_\d{2}", tag):
        raise ValueError(f"Unrecognized UniSave release label {record!r}")
    return tuple(map(int, tag.split("_")))


def sequence_alignment(construct, historical):
    aligner = Align.PairwiseAligner(mode="local")
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    best = next(iter(aligner.align(construct, historical)), None)
    if best is None:
        return {"aligned_identity": 0.0, "construct_aligned_coverage": 0.0}
    length = identical = 0
    for (start, end), (ref_start, ref_end) in zip(*best.aligned, strict=True):
        length += int(end - start)
        identical += sum(a == b for a, b in zip(construct[start:end], historical[ref_start:ref_end], strict=True))
    return {"aligned_identity": identical / length, "construct_aligned_coverage": length / len(construct)}


def historical_record(item, cache):
    accession = item["uniprot"][0]
    history_url = f"{UNISAVE}/{accession}"
    raw_history = fetch(history_url, cache / f"{accession}.json", missing_ok=True)
    records = json.loads(raw_history)["results"] if raw_history else []
    target = release_version(RELEASE)
    results = [
        record for record in records
        if release_version(record["firstRelease"]) <= target <= release_version(record["lastRelease"])
    ]
    if len(results) > 1:
        raise ValueError(f"Multiple UniSave entry versions cover {RELEASE} for {accession}")
    row = {
        "key": item["key"], "uniprot": accession, "construct_length": len(item["sequence"]),
        "history_url": history_url, "history_sha256": hashlib.sha256(raw_history).hexdigest(),
        "canonical_available_in_release": bool(results),
    }
    if not results:
        return row
    version = results[0]
    url = f"{history_url}?versions={version['entryVersion']}&format=fasta"
    data = fetch(url, cache / f"{accession}-{version['entryVersion']}.fasta")
    title, *lines = data.decode("ascii").strip().splitlines()
    if f"|{accession}|" not in title or not lines or any(line.startswith(">") for line in lines):
        raise ValueError(f"Unexpected historical UniSave FASTA for {accession}")
    sequence = "".join(lines)
    construct = item["sequence"]
    return {
        **row, "historical_fasta_url": url, "historical_fasta_sha256": hashlib.sha256(data).hexdigest(),
        "sequence_version": version["sequenceVersion"], "entry_version": version["entryVersion"],
        "historical_length": len(sequence), "exact_full_match": construct == sequence,
        "exact_contiguous_subsequence": construct in sequence,
        **sequence_alignment(construct, sequence),
    }


def write_pairs(path, pairs):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(pairs[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(pairs)
    path.write_bytes(gzip.compress(stream.getvalue().encode("ascii"), mtime=0))


def summarize(root, pairs, cath, historical, lock):
    assignment = {row["key"]: row for row in cath}
    test = [key for key, row in assignment.items() if row["split"] == "test"]
    dev = [key for key, row in assignment.items() if row["split"] != "test"]
    structural = [row for row in pairs if min(row["tm_test"], row["tm_development"]) >= 0.5]
    structural_test = {row["test"] for row in structural}
    shared_domain = {
        (heldout, other): sorted(assignment[heldout]["superfamilies"].keys() & assignment[other]["superfamilies"].keys())
        for heldout, other in itertools.product(test, dev)
    }
    shared_domain = {pair: codes for pair, codes in shared_domain.items() if codes}
    homologous_test = {heldout for heldout, _ in shared_domain}
    marked = structural_test | homologous_test
    compared = [key for key in test if assignment[key]["superfamilies"]]
    available = [row for row in historical if row["canonical_available_in_release"]]
    scores = read_json(root / "results/study/per_protein_ap.json")
    comparator = read_json(root / "results/study/heldout_metrics.json")["selected_static_baseline"]

    def subset(keys):
        return {
            "n": len(keys),
            "full_macro_ap": sum(scores[key]["full"] for key in keys) / len(keys) if keys else None,
            "static_macro_ap": sum(scores[key][comparator] for key in keys) / len(keys) if keys else None,
        }

    return {
        "frozen_cohort_sha256": lock["cohort_sha256"],
        "frozen_predictions_sha256": lock["scores_sha256"],
        "structural_comparison": {
            "program": "US-align", "upstream_commit": USALIGN_COMMIT,
            "normalization": "minimum of TM-scores normalized independently to each observed chain length",
            "cutoff": 0.5, "comparison_pairs": len(pairs),
            "high_similarity_pairs": len(structural), "heldout_with_high_similarity": len(structural_test),
        },
        "cath": {
            "source": PDBe, "heldout_with_mappings": len(compared), "development_with_mappings": sum(bool(assignment[k]["superfamilies"]) for k in dev),
            "pairs_sharing_superfamily": len(shared_domain), "heldout_sharing_superfamily": len(homologous_test),
            "shared_superfamilies": sorted({code for codes in shared_domain.values() for code in codes}),
            "heldout_with_both_flags": len(structural_test & homologous_test),
            "heldout_with_either_flag": len(marked),
        },
        "historical_pretraining_proxy": {
            "source": UNISAVE, "release": RELEASE, "heldout_examined": len(historical),
            "canonical_available": len(available),
            "canonical_exact_full_matches": sum(row["exact_full_match"] for row in available),
            "construct_exact_contiguous_matches_including_full": sum(row["exact_contiguous_subsequence"] for row in available),
            "construct_ge_95_identity_ge_90_coverage": sum(
                row["aligned_identity"] >= 0.95 and row["construct_aligned_coverage"] >= 0.9 for row in available
            ),
            "actual_checkpoint_training_membership_verified": False,
        },
        "post_hoc_frozen_scores": {
            "either_structural_or_cath_flag": subset(sorted(marked)),
            "neither_flag_with_a_cath_mapping": subset(sorted(set(compared) - marked)),
            "neither_flag_without_a_cath_mapping": subset(sorted(set(test) - set(compared) - marked)),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--usalign", required=True, type=Path)
    parser.add_argument("--reuse-alignments", action="store_true", help="Use completed US-align TSVs in build/leakage")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    cohort, lock = cohort_inputs(root)
    workspace = root / "build/leakage"
    staging = root / "build/study"
    write_json(staging / "cohort.json", cohort)
    if digest(staging / "cohort.json") != lock["cohort_sha256"]:
        raise ValueError("Regenerated cohort digest differs from published lock")
    acquire_coordinates(root)
    positions = chain_inputs(root, cohort, workspace)
    testing = [row for row in cohort if row["split"] == "test"]
    (workspace / "alignments").mkdir(exist_ok=True)
    (workspace / "development.txt").write_text(
        "".join(f"{row['apo']}\n" for row in cohort if row["split"] != "test"), encoding="ascii"
    )
    with ThreadPoolExecutor(max_workers=8) as pool:
        if not args.reuse_alignments:
            list(pool.map(lambda item: run_alignment(args.usalign.resolve(), workspace, item), testing))
        cath = list(pool.map(lambda item: cath_domains(item, positions[item["key"]], workspace / "cath"), cohort))
        historical = list(pool.map(lambda item: historical_record(item, workspace / "unisave"), testing))
    pairs = parse_alignments(cohort, workspace, positions)
    write_pairs(workspace / "structural_pairs.csv.gz", pairs)
    write_json(workspace / "cath_chain_domains.json", cath)
    write_json(workspace / "unisave_history.json", historical)
    summary = summarize(root, pairs, cath, historical, lock)
    write_json(workspace / "overlap_summary.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
