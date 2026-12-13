"""Amino acid distribution calculation, distance metrics, and distribution plots."""

from collections import Counter
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np

from .sequences import AA_3_TO_1, AA_ORDER_3, CODONS_PER_AA


def get_aa_distribution(
    sequences: str | Iterable[str],
    relative: bool = True,
    one_letter: bool = False,
) -> dict[str, float]:
    """
    Compute amino acid frequencies across one or more protein sequences.

    Non-standard characters (such as stop symbols '_') are excluded from totals.
    """
    if isinstance(sequences, str):
        mega_seq = sequences
    else:
        mega_seq = "".join(sequences)

    counts = Counter(mega_seq)
    total_residues = sum(counts[aa_1] for aa_1 in AA_3_TO_1.values())

    distribution: dict[str, float] = {}
    for aa_3 in AA_ORDER_3:
        aa_1 = AA_3_TO_1[aa_3]
        count = counts[aa_1]
        key = aa_1 if one_letter else aa_3
        if relative and total_residues > 0:
            distribution[key] = count / total_residues
        else:
            distribution[key] = float(count) if relative else count

    return distribution


def asymptotic_aa_distribution() -> dict[str, float]:
    """Return the theoretical asymptotic amino acid frequencies (|C_aa| / 61) for random ORFs."""
    return {aa_3: CODONS_PER_AA[aa_3] / 61 for aa_3 in AA_ORDER_3}


def compute_rmse(dist_p: dict[str, float], dist_q: dict[str, float]) -> float:
    """Compute the Root Mean Square Error (RMSE) between two distribution dictionaries."""
    keys = set(dist_p.keys()) | set(dist_q.keys())
    array_p = np.array([dist_p.get(k, 0.0) for k in keys], dtype=float)
    array_q = np.array([dist_q.get(k, 0.0) for k in keys], dtype=float)
    return float(np.sqrt(np.mean((array_p - array_q) ** 2)))


def plot_aa_distribution(
    aa_dist: dict[str, float],
    title: str = "Amino Acid Distribution in ORFs",
) -> None:
    """Plot a bar chart of amino acid frequencies or counts."""
    aa_names = list(aa_dist.keys())
    values = list(aa_dist.values())

    plt.figure(figsize=(10, 6))
    plt.bar(aa_names, values, color="teal", alpha=0.9, width=0.6)
    plt.title(title, fontsize=14)
    plt.xlabel("Amino Acid", fontsize=12)
    ylabel = "Relative Frequency" if values and max(values) <= 1.0 else "Absolute Count"
    plt.ylabel(ylabel, fontsize=12)
    plt.xticks(rotation=45)
    plt.grid(axis="y", linestyle="--", alpha=0.7)
    plt.tight_layout()
    plt.show()


def plot_theoretical_orf_lengths(max_length: int = 150) -> None:
    """Plot the theoretical geometric distribution Geom(3/64) of random ORF peptide lengths."""
    p_stop = 3 / 64
    p_nostop = 61 / 64

    lengths = np.arange(1, max_length + 1)
    probs = (p_nostop ** (lengths - 1)) * p_stop

    plt.figure(figsize=(8, 5))
    plt.bar(lengths, probs, color="steelblue", alpha=0.8)
    plt.title("Theoretical Length Distribution of Random ORFs", fontsize=14)
    plt.xlabel("ORF Length (N amino acids)", fontsize=12)
    plt.ylabel("Probability P(N)", fontsize=12)
    plt.xlim(0, max_length)
    plt.grid(axis="y", linestyle="--", alpha=0.7)
    plt.tight_layout()
    plt.show()
