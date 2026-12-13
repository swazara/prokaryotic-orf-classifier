"""Threshold optimization, peptide classification, and 6-frame ORF scanning."""

from __future__ import annotations

from typing import Callable

import numpy as np

from .distributions import compute_rmse, get_aa_distribution
from .sequences import find_orfs, reading_frames, translate_dna


def find_optimal_threshold(
    natural_scores: np.ndarray | list[float],
    artificial_scores: np.ndarray | list[float],
) -> tuple[float, float, float]:
    """
    Find the threshold t that maximizes Youden's J statistic (TPR - FPR)
    under the decision rule: score <= t => natural.

    Returns (optimal_threshold, tpr, fpr).
    """
    scores = np.concatenate([natural_scores, artificial_scores])
    labels = np.concatenate([
        np.ones(len(natural_scores)),
        np.zeros(len(artificial_scores)),
    ])
    thresholds = np.sort(np.unique(scores))

    tpr_list: list[float] = []
    fpr_list: list[float] = []
    for t in thresholds:
        pred_natural = scores <= t
        tp = np.sum(pred_natural & (labels == 1))
        fn = np.sum(~pred_natural & (labels == 1))
        fp = np.sum(pred_natural & (labels == 0))
        tn = np.sum(~pred_natural & (labels == 0))
        tpr_list.append(float(tp / (tp + fn)))
        fpr_list.append(float(fp / (fp + tn)))

    tpr_arr = np.array(tpr_list)
    fpr_arr = np.array(fpr_list)
    best_idx = int(np.argmax(tpr_arr - fpr_arr))

    return float(thresholds[best_idx]), float(tpr_arr[best_idx]), float(fpr_arr[best_idx])


def classify_peptide(
    peptide: str,
    natural_dist: dict[str, float],
    rmse_threshold: float,
    length_threshold: int,
) -> tuple[str, dict] | None:
    """
    Classify a peptide as 'natural' or 'artificial' in two stages:
      1) minimum length filter (length >= length_threshold)
      2) amino acid composition RMSE against natural_dist (rmse <= rmse_threshold)

    Returns (label, info) or None if the peptide is empty.
    """
    length = len(peptide)
    if length == 0:
        return None

    if length < length_threshold:
        return ("artificial", {"reason": "length", "length": length})

    obs_dist = get_aa_distribution(peptide)
    rmse = compute_rmse(obs_dist, natural_dist)
    label = "natural" if rmse <= rmse_threshold else "artificial"
    return (label, {"reason": "rmse", "rmse": rmse})


def scan_orfs(
    dna_seq: str,
    natural_dist: dict[str, float],
    rmse_threshold: float,
    length_threshold: int,
    classifier: Callable = classify_peptide,
) -> list[tuple[str, str, dict]]:
    """
    Scan all 6 reading frames of a DNA sequence for ORFs and classify each peptide.

    Returns a list of (peptide, label, info) tuples with 0-based coordinates on dna_seq.
    """
    frames = reading_frames(dna_seq)
    seq_len = len(dna_seq)
    results: list[tuple[str, str, dict]] = []

    for frame_idx, frame_seq in enumerate(frames):
        is_reverse = frame_idx >= 3
        offset = frame_idx % 3

        frame_orfs = find_orfs(frame_seq, find_all=True, with_positions=True)

        for orf_seq, f_start, f_end in frame_orfs:
            peptide = translate_dna(orf_seq, frame=0)

            classification = classifier(peptide, natural_dist, rmse_threshold, length_threshold)
            if classification is None:
                continue
            label, info = classification

            if not is_reverse:
                pos_start = offset + f_start
                pos_end = offset + f_end
            else:
                pos_start = seq_len - offset - f_end
                pos_end = seq_len - offset - f_start

            enriched_info = {
                **info,
                "frame": frame_idx,
                "strand": "-" if is_reverse else "+",
                "pos_start": pos_start,
                "pos_end": pos_end,
            }
            results.append((peptide, label, enriched_info))

    return results
