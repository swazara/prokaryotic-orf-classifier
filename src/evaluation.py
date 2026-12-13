"""GenBank parsing, interval-indexed ORF evaluation, and confusion matrix plotting."""

import bisect
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO

from .classifier import scan_orfs


def read_genbank_genome(
    genbank_path: str | Path,
) -> list[tuple[str, list[tuple[int, int, str]], str]]:
    """
    Read a GenBank (.gb/.gbff) file containing one or more replicons.

    Returns a list of (dna_seq, real_cds, record_id) tuples per record, where
    real_cds is a list of (start, end, strand) 0-based half-open intervals.
    """
    replicons: list[tuple[str, list[tuple[int, int, str]], str]] = []

    for record in SeqIO.parse(str(genbank_path), "genbank"):
        dna_seq = str(record.seq).upper()

        real_cds: list[tuple[int, int, str]] = []
        for feature in record.features:
            if feature.type != "CDS":
                continue
            start = int(feature.location.start)
            end = int(feature.location.end)
            strand = "+" if feature.location.strand == 1 else "-"
            real_cds.append((start, end, strand))

        replicons.append((dna_seq, real_cds, record.id))

    return replicons


def _build_strand_index(scanner_results: list[tuple[str, str, dict]]) -> dict[str, tuple[list[int], list]]:
    """Group predicted ORFs by strand and sort by pos_start for bisect lookup."""
    by_strand: dict[str, list] = {"+": [], "-": []}
    for entry in scanner_results:
        _, _, info = entry
        by_strand[info["strand"]].append(entry)

    index: dict[str, tuple[list[int], list]] = {}
    for strand, entries in by_strand.items():
        entries.sort(key=lambda e: e[2]["pos_start"])
        start_positions = [e[2]["pos_start"] for e in entries]
        index[strand] = (start_positions, entries)
    return index


def _overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Return the number of overlapping bases between two half-open intervals."""
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def _overlapping_candidates(
    cds_start: int,
    cds_end: int,
    index: dict[str, tuple[list[int], list]],
    strand: str,
) -> list:
    """Return predicted ORFs on the given strand that can overlap [cds_start, cds_end)."""
    start_positions, entries = index[strand]
    limit = bisect.bisect_left(start_positions, cds_end)
    return [entry for entry in entries[:limit] if entry[2]["pos_end"] > cds_start]


def evaluate_scanner(
    scanner_results: list[tuple[str, str, dict]],
    real_cds: list[tuple[int, int, str]],
    overlap_threshold: float = 0.5,
) -> dict:
    """
    Evaluate predicted ORFs against annotated CDS regions.

    A CDS is counted as TP if at least one 'natural' predicted ORF on the same strand
    overlaps >= overlap_threshold of the CDS length. Predicted ORFs that do not match
    any real CDS are counted as FP ('natural') or TN ('artificial').
    """
    index = _build_strand_index(scanner_results)

    n_orfs = len(scanner_results)
    orf_matched_cds = [False] * n_orfs
    entry_to_idx = {id(entry): idx for idx, entry in enumerate(scanner_results)}

    cds_detected = [False] * len(real_cds)

    for cds_idx, (c_start, c_end, c_strand) in enumerate(real_cds):
        cds_len = c_end - c_start
        for entry in _overlapping_candidates(c_start, c_end, index, c_strand):
            _, label, info = entry
            ov = _overlap(info["pos_start"], info["pos_end"], c_start, c_end)
            if ov / cds_len >= overlap_threshold:
                orf_matched_cds[entry_to_idx[id(entry)]] = True
                if label == "natural":
                    cds_detected[cds_idx] = True

    tp = sum(cds_detected)
    fn = len(real_cds) - tp

    fp = 0
    tn = 0
    for orf_idx, (_, label, _) in enumerate(scanner_results):
        if orf_matched_cds[orf_idx]:
            continue
        if label == "natural":
            fp += 1
        else:
            tn += 1

    return {
        "TP": tp,
        "FP": fp,
        "TN": tn,
        "FN": fn,
        "detected_cds": [cds for cds, det in zip(real_cds, cds_detected) if det],
        "missed_cds": [cds for cds, det in zip(real_cds, cds_detected) if not det],
    }


def plot_confusion_matrix(tp: int, fp: int, tn: int, fn: int) -> None:
    """Plot the asymmetric confusion matrix and print sensitivity, specificity, and precision."""
    matrix = np.array([[tp, fn], [fp, tn]])

    fig, ax = plt.subplots(figsize=(4, 4))
    cmap = "managua" if "managua" in plt.colormaps() else "viridis"
    ax.imshow(matrix, cmap=cmap)

    row_labels = ["Actual Positive", "Actual Negative"]
    col_labels = ["Pred. Positive", "Pred. Negative"]
    ax.set_xticks([0, 1])
    ax.set_yticks([0, 1])
    ax.set_xticklabels(col_labels)
    ax.set_yticklabels(row_labels)

    for i in range(2):
        for j in range(2):
            ax.text(j, i, str(matrix[i, j]), ha="center", va="center", fontsize=14)

    ax.set_title("Confusion Matrix")
    plt.tight_layout()
    plt.show()

    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
    specificity = tn / (tn + fp) if (tn + fp) > 0 else float("nan")
    precision = tp / (tp + fp) if (tp + fp) > 0 else float("nan")

    print()
    print(f"Sensitivity: {sensitivity:.3f}")
    print(f"Specificity: {specificity:.3f}")
    print(f"Precision:   {precision:.3f}")


def evaluate_genome(
    genbank_path: str | Path,
    natural_dist: dict[str, float],
    rmse_threshold: float,
    length_threshold: int,
    overlap_threshold: float = 0.5,
    verbose: bool = True,
) -> dict[str, int]:
    """Run scan_orfs and evaluate_scanner across all replicons in a GenBank file."""
    replicons = read_genbank_genome(genbank_path)
    tp_total = fp_total = tn_total = fn_total = 0

    if verbose:
        print(f"Records found: {len(replicons)}")

    for dna_seq, real_cds, record_id in replicons:
        results = scan_orfs(dna_seq, natural_dist, rmse_threshold, length_threshold)
        metrics = evaluate_scanner(results, real_cds, overlap_threshold=overlap_threshold)
        if verbose:
            print(
                f"Record {record_id}: TP={metrics['TP']} FP={metrics['FP']} "
                f"TN={metrics['TN']} FN={metrics['FN']}"
            )
        tp_total += metrics["TP"]
        fp_total += metrics["FP"]
        tn_total += metrics["TN"]
        fn_total += metrics["FN"]

    return {"tp": tp_total, "fp": fp_total, "tn": tn_total, "fn": fn_total}
