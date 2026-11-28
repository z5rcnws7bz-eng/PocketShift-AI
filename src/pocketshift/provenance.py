"""Download and verify immutable research inputs."""
import hashlib
import json
import os
import shutil
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen


def write_json(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            json.dump(payload, handle, indent=2, sort_keys=True, allow_nan=False)
            handle.write("\n")
            handle.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def verify_file(path: Path, expected: str) -> None:
    with path.open("rb") as handle:
        actual = hashlib.file_digest(handle, "sha256").hexdigest()
    if actual != expected:
        raise ValueError(
            f"SHA-256 mismatch for {path}: expected {expected}, got {actual}. "
            "Preserve the file for inspection before deliberately replacing it."
        )


def fetch(root: Path, raw: Path, *, download: bool = True) -> dict:
    config = json.loads((root / "configs/sources.json").read_text(encoding="utf-8"))
    records = {}
    for group, source in config.items():
        for name, spec in source["files"].items():
            relative = Path(group) / name
            target = raw / relative
            if download and not target.exists():
                target.parent.mkdir(parents=True, exist_ok=True)
                with NamedTemporaryFile(dir=target.parent, delete=False) as handle:
                    temporary = Path(handle.name)
                    try:
                        request = Request(spec["url"], headers={"User-Agent": "PocketShift-AI/0.1"})
                        with urlopen(request, timeout=45) as response:
                            shutil.copyfileobj(response, handle)
                        handle.close()
                        verify_file(temporary, spec["sha256"])
                        try:
                            os.link(temporary, target)
                        except FileExistsError:
                            pass  # Another run published the file first.
                    finally:
                        temporary.unlink(missing_ok=True)
            if not target.is_file():
                raise ValueError(f"Missing source file {target}. Run make data first.")
            verify_file(target, spec["sha256"])
            records[relative.as_posix()] = {
                **spec,
                "project": source["project"],
                "license": source["license"],
                "bytes": target.stat().st_size,
            }
    return records
