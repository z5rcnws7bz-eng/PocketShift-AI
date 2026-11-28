"""Acquire immutable apo mmCIF files for the frozen human study cohort."""
import hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import sleep
from urllib.error import URLError
from urllib.request import urlopen

from pocketshift.families import read_json
from pocketshift.provenance import verify_file, write_json


def download(url: str, target: Path, expected: str | None = None) -> str:
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        for attempt in range(4):
            try:
                with NamedTemporaryFile(dir=target.parent, delete=False) as handle:
                    temporary = Path(handle.name)
                    try:
                        with urlopen(url, timeout=40) as response:
                            while chunk := response.read(65536):
                                handle.write(chunk)
                        handle.close()
                        if expected:
                            verify_file(temporary, expected)
                        temporary.replace(target)
                    finally:
                        temporary.unlink(missing_ok=True)
                break
            except (URLError, TimeoutError):
                if attempt == 3:
                    raise
                sleep(2 ** attempt)
    if expected:
        verify_file(target, expected)
    with target.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def acquire_coordinates(root):
    results = root / "build/study"
    cohort = read_json(results / "cohort.json")
    prior = root / "data/manifests/study_inputs.json"
    expected = read_json(prior)["coordinates"] if prior.is_file() else {}

    def fetch(item):
        entry = item["apo"]
        url = f"https://files.rcsb.org/download/{entry}.cif.gz"
        target = root / f"data/raw/study/{entry}.cif.gz"
        digest = download(url, target, expected.get(entry, {}).get("sha256"))
        return entry, {"url": url, "sha256": digest, "bytes": target.stat().st_size}

    with ThreadPoolExecutor(max_workers=8) as pool:
        files = dict(pool.map(fetch, cohort))
    write_json(results / "coordinates.json", files)
    return {"apo_files": len(files), "bytes": sum(item["bytes"] for item in files.values())}


def acquire_esm(root):
    config = read_json(root / "configs/study.json")
    results = root / "build/study"
    filenames = ("config.json", "model.safetensors", "special_tokens_map.json", "tokenizer_config.json", "vocab.txt")
    model_root = root / "data/raw/esm"
    base = f"https://huggingface.co/{config['esm_model']}/resolve/{config['esm_revision']}"
    prior = root / "data/manifests/study_inputs.json"
    expected = read_json(prior)["esm"] if prior.is_file() else {}
    manifest = {}
    for name in filenames:
        url = f"{base}/{name}"
        sha = download(url, model_root / name, expected.get(name, {}).get("sha256"))
        manifest[name] = {"url": url, "sha256": sha}
    write_json(results / "esm_inputs.json", manifest)
    return model_root
