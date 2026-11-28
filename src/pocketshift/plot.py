"""Generate a source-linked figure from the BACE1 correspondence table."""
import csv
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot_case(output: Path, case: dict) -> None:
    with (output / "bace1_residue_displacement.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    positions = np.arange(1, case["apo"]["construct_positions"] + 1)
    displacement = np.full(len(positions), np.nan)
    for row in rows:
        displacement[int(row["label_seq_id"]) - 1] = float(row["displacement_angstrom"])

    fig, ax = plt.subplots(figsize=(8, 3.1), layout="constrained")
    ax.plot(positions, displacement, color="#1e6372", linewidth=1.1)
    ax.set(
        xlabel="Deposited construct position (label_seq_id)",
        ylabel="Displacement (Å)",
        xlim=(1, len(positions)),
        ylim=(0, None),
    )
    ax.set_title("Human BACE1 Cα displacement after apo–holo superposition",
                 loc="left", fontsize=12, weight="bold")
    ax.text(
        0.99, 0.94,
        f"3TPJ vs 3TPP · chain A\n{case['matched_alpha_carbons']} matched Cα atoms",
        transform=ax.transAxes, ha="right", va="top", fontsize=9,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dddddd", linewidth=0.6)
    fig.savefig(output / "bace1_displacement.png", dpi=220)
    plt.close(fig)
