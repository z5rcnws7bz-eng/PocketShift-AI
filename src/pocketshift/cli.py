"""Run the research pilot from a repository checkout."""
import argparse
import platform
import sys
from datetime import date
from importlib.metadata import version
from pathlib import Path

from pocketshift.benchmark import audit_benchmark
from pocketshift.plot import plot_case
from pocketshift.provenance import fetch, write_json
from pocketshift.structure import analyze_bace1


def run(command: str, root: Path) -> Path:
    raw = root / "data/raw"
    output = root / "build/results"
    if command == "data":
        path = output / "input_manifest.json"
        payload = {"verified_on": date.today().isoformat(), "files": fetch(root, raw)}
    elif command == "audit":
        fetch(root, raw, download=False)
        path = output / "cryptobench_audit.json"
        payload = audit_benchmark(raw / "cryptobench")
    elif command == "case":
        fetch(root, raw, download=False)
        path = output / "bace1_summary.json"
        payload = analyze_bace1(raw / "rcsb", output)
        plot_case(output, payload)
    elif command == "environment":
        path = output / "environment.json"
        payload = {
            "system": platform.system(),
            "machine": platform.machine(),
            "python": platform.python_version(),
            "packages": {name: version(name) for name in ("pocketshift-ai", "biopython", "numpy", "matplotlib")},
        }
    else:
        raise ValueError(f"Unknown command {command!r}")
    write_json(path, payload)
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("data", "audit", "case", "environment"))
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="repository checkout")
    args = parser.parse_args()
    try:
        path = run(args.command, args.root.resolve())
    except (OSError, KeyError, ValueError) as exc:
        parser.exit(1, f"pocketshift: {exc}\n")
    print(path)


if __name__ == "__main__":
    sys.exit(main())
