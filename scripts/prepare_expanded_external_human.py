"""Pin source-pair eligibility and resolve independent human apo and holo chains."""
import argparse
import hashlib
import json
import pickle
import re
import zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from html.parser import HTMLParser
from pathlib import Path

from pocketshift.families import metadata_batch
from pocketshift.provenance import write_json
from pocketshift.study_data import download
from prepare_new_cohort import human_candidates
from screen_expanded_external_human import ARCHIVE, WORK, previous_inputs

CRYPTOBANK = "https://zenodo.org/api/records/19099155/files/cryptobank_dataset_11_08_2025.zip/content"
CRYPTOBANK_SHA = "9e9b5a348911876747bdcb78fc050412001ab110e0c56400b544a321356da5f7"
D3PM = "https://www.d3pharma.com/D3PM/pocket_apo_com.php"
D3PM_SHA = "5d29522a35ef4947fef54c09ba2011b5344d43b315964aabbc146b0daa74bf72"
HUMAN_ACCESSIONS_SHA = "d4bbe55baf59df9df3d27730a5c2ff03bc80bce67954d0794adf0ed18e1b52be"
PDB_CHAIN = re.compile(r"([0-9][A-Z0-9]{3})_([A-Za-z0-9]+)")


class OmittedMolecule:
    def __setstate__(self, state):
        pass


_OMITTED_MOLECULE = OmittedMolecule()


class ReleaseReader(pickle.Unpickler):
    """Ignore RDKit fingerprint and molecule objects in the hash-pinned release."""

    def find_class(self, module, name):
        if module.startswith("rdkit."):
            return lambda *args: _OMITTED_MOLECULE
        return super().find_class(module, name)


def cryptobank_release(path):
    import pandas as pd  # Required only to rebuild the source manifest and label extraction.

    download(CRYPTOBANK, path, CRYPTOBANK_SHA)
    with zipfile.ZipFile(path) as archive, archive.open("cryptobank_dataset_11_08_2025.pkl") as file:
        table = ReleaseReader(file).load()
    if not isinstance(table, pd.DataFrame) or len(table) != 5989860:
        raise ValueError("Unexpected CryptoBank release data")
    return table


def source_pair(source, accession, apo_key, holo_key, ccd, score, **fields):
    a, h = PDB_CHAIN.fullmatch(apo_key), PDB_CHAIN.fullmatch(holo_key)
    if not a or not h or a[1] == h[1] or not re.fullmatch(r"[A-Z0-9]{2,5}", ccd):
        return None
    return {
        "source": source, "accession": accession,
        "pdb": a[1], "chain": a[2], "holo_pdb": h[1], "holo_chain": h[2],
        "ligand": ccd, "source_score": float(score), **fields,
    }


def cryptobank_pairs(table, human, previous):
    old_pdb = {row["apo"] for row in previous}
    old_uniprot = {u for row in previous for u in row["uniprot"]} | {"P56817"}
    eligible = (
        table["crypticity"].fillna(False) & (table["selected_score"] >= 0.50)
        & ~table["alphafold"] & (table["nonpolymer_entity_count_apo"] == 0)
        & table["sequence_length_apo"].between(40, 700)
        & table["uniprot_accession_apo"].isin(human - old_uniprot)
        & ~table["rcsb_id_apo"].isin(old_pdb) & ~table["rcsb_id"].isin(old_pdb)
    )
    fields = [
        "uniprot_accession_apo", "uniprot_accession", "structureId_apo", "structureId",
        "ligandId", "selected_score", "resid", "sequence_apo", "sequence",
    ]
    subset = table.loc[eligible, fields].copy()
    # Release rows remain addressable even when pandas index values repeat.
    subset["ordinal"] = eligible.to_numpy(dtype=bool, na_value=False).nonzero()[0]
    for a, h, apo, holo, ligand, score, ligand_id, seq_a, seq_h, ordinal in subset.itertuples(index=False, name=None):
        if not all(isinstance(x, str) for x in (a, h, apo, holo, ligand, seq_a, seq_h)) or a != h or seq_a != seq_h:
            continue
        row = source_pair("cryptobank", a, apo, holo, ligand, score, source_ordinal=int(ordinal),
                          ligand_author_id=int(ligand_id), source_sequence=seq_a)
        if row:
            yield row


class PocketRows(HTMLParser):
    """Extract data cells from the D3PM release's ligand-free/ligand-bound table."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.rows = []
        self.row = None
        self.cell = None

    def handle_starttag(self, tag, _attrs):
        if tag == "tr":
            self.row = []
        if tag == "td" and self.row is not None:
            self.cell = []

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)

    def handle_endtag(self, tag):
        if tag == "td" and self.cell is not None:
            self.row.append("".join(self.cell).strip())
            self.cell = None
        if tag == "tr" and self.row is not None:
            if self.row:
                self.rows.append(self.row)
            self.row = None


def d3pm_pairs(path):
    download(D3PM, path, D3PM_SHA)
    parser = PocketRows()
    parser.feed(path.read_text(encoding="utf-8"))
    if len(parser.rows) != 865 or any(len(row) != 10 for row in parser.rows):
        raise ValueError("Unexpected D3PM source table layout")
    for ordinal, data in enumerate(parser.rows):
        accession, apo, x, holo, ccd, y, _motion, _residues, rmsd, _drugbank = data
        try:
            volume_apo, volume_holo, rmsd = float(x), float(y), float(rmsd)
        except ValueError:
            continue
        if volume_apo <= 0 or 5 * volume_holo < 6 * volume_apo or rmsd < 1.0:
            continue
        row = source_pair("d3pm", accession, apo, holo, ccd, rmsd, source_ordinal=ordinal,
                          volume_apo=volume_apo, volume_holo=volume_holo)
        if row:
            yield row


def key(row, *, holo=False):
    if holo:
        return f"{row['holo_pdb']}:{row['holo_chain']}"
    return f"{row['pdb']}:{row['chain']}"


def metadata_lookup(ids):
    path = WORK / "rcsb_metadata.json"
    batches = [ids[i:i + 35] for i in range(0, len(ids), 35)]
    if path.is_file():
        cached = json.loads(path.read_text(encoding="utf-8"))
        if cached["queried"] == ids:
            return cached["entries"]
    with ThreadPoolExecutor(max_workers=8) as pool:
        entries = {e["rcsb_id"]: e for batch in pool.map(metadata_batch, batches) for e in batch if e}
    write_json(path, {"queried": ids, "entries": entries})
    return entries


def manifest(pairs, previous):
    old_ids = {row["apo"] for row in previous}
    old_accessions = {u for row in previous for u in row["uniprot"]} | {"P56817"}
    pairs = sorted(
        (row for row in pairs if row["accession"] not in old_accessions and
         not ({row["pdb"], row["holo_pdb"]} & old_ids)),
        key=lambda row: (row["source"], -row["source_score"], key(row), key(row, holo=True),
                         row["ligand"], row["source_ordinal"]),
    )
    ids = sorted({row[field] for row in pairs for field in ("pdb", "holo_pdb")})
    entries = metadata_lookup(ids)
    apo_sources = {key(row): row for row in pairs}
    holo_sources = {
        key(row, holo=True): {**row, "pdb": row["holo_pdb"], "chain": row["holo_chain"]}
        for row in pairs
    }
    apo = human_candidates(apo_sources, previous, work=WORK / "apo", archive=ARCHIVE / "apo", entries=entries)["rows"]
    holo = human_candidates(holo_sources, previous, work=WORK / "holo", archive=ARCHIVE / "holo", entries=entries)["rows"]

    candidates, selected_pairs, seen_apo, seen_accessions = [], {}, set(), set()
    stats = {source: Counter(offered=0, resolved=0, selected=0) for source in ("cryptobank", "d3pm")}
    for row in pairs:
        stats[row["source"]]["offered"] += 1
        a, h = apo.get(key(row)), holo.get(key(row, holo=True))
        if not a or not h or a["uniprot"] != [row["accession"]] or h["uniprot"] != a["uniprot"]:
            continue
        if row["source"] == "cryptobank" and a["sequence"] != h["sequence"]:
            continue
        stats[row["source"]]["resolved"] += 1
        if row["pdb"] in seen_apo or row["accession"] in seen_accessions:
            continue
        seen_apo.add(row["pdb"])
        seen_accessions.add(row["accession"])
        candidate = {**a, "source": row["source"]}
        candidates.append(candidate)
        selected_pairs[a["key"]] = {
            **{k: v for k, v in row.items() if k != "source_sequence"}, "holo_construct": h,
        }
        stats[row["source"]]["selected"] += 1
    return {
        "inputs": {"cryptobank_sha256": CRYPTOBANK_SHA, "d3pm_sha256": D3PM_SHA,
                   "human_uniprot_lookup_sha256": HUMAN_ACCESSIONS_SHA},
        "scope_pairs": {source: dict(counts) for source, counts in stats.items()},
        "candidates": sorted(candidates, key=lambda row: row["key"]),
        "source_pairs": selected_pairs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cryptobank-release", type=Path, required=True)
    parser.add_argument("--human-accessions", type=Path, required=True)
    parser.add_argument("--d3pm-release", type=Path, required=True)
    args = parser.parse_args()
    contents = args.human_accessions.read_bytes()
    if hashlib.sha256(contents).hexdigest() != HUMAN_ACCESSIONS_SHA:
        raise ValueError("Human UniProt prefilter differs from the archived snapshot")
    previous, _, _, _ = previous_inputs()
    pairs = list(cryptobank_pairs(cryptobank_release(args.cryptobank_release),
                                 set(contents.decode("ascii").splitlines()), previous))
    pairs.extend(d3pm_pairs(args.d3pm_release))
    data = manifest(pairs, previous)
    write_json(WORK / "candidate_manifest.json", data)
    print(data["scope_pairs"], flush=True)


if __name__ == "__main__":
    main()
