"""Sequence generation, reading-frame extraction, translation, and FASTA I/O."""

from __future__ import annotations

import random
from pathlib import Path

import numpy as np
from Bio import SeqIO

DNA_BASES = ("A", "T", "C", "G")
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})

GENETIC_CODE: dict[str, str] = {
    "ATA": "I", "ATC": "I", "ATT": "I", "ATG": "M",
    "ACA": "T", "ACC": "T", "ACG": "T", "ACT": "T",
    "AAC": "N", "AAT": "N", "AAA": "K", "AAG": "K",
    "AGC": "S", "AGT": "S", "AGA": "R", "AGG": "R",
    "CTA": "L", "CTC": "L", "CTG": "L", "CTT": "L",
    "CCA": "P", "CCC": "P", "CCG": "P", "CCT": "P",
    "CAC": "H", "CAT": "H", "CAA": "Q", "CAG": "Q",
    "CGA": "R", "CGC": "R", "CGG": "R", "CGT": "R",
    "GTA": "V", "GTC": "V", "GTG": "V", "GTT": "V",
    "GCA": "A", "GCC": "A", "GCG": "A", "GCT": "A",
    "GAC": "D", "GAT": "D", "GAA": "E", "GAG": "E",
    "GGA": "G", "GGC": "G", "GGG": "G", "GGT": "G",
    "TCA": "S", "TCC": "S", "TCG": "S", "TCT": "S",
    "TTC": "F", "TTT": "F", "TTA": "L", "TTG": "L",
    "TAC": "Y", "TAT": "Y", "TAA": "_", "TAG": "_",
    "TGC": "C", "TGT": "C", "TGA": "_", "TGG": "W",
}

# Ordered by number of synonymous codons (descending)
AA_ORDER_3: list[str] = [
    "Leu", "Ser", "Arg", "Val", "Pro", "Thr", "Ala", "Gly", "Ile",
    "Phe", "Tyr", "His", "Gln", "Asn", "Lys", "Asp", "Glu", "Cys",
    "Met", "Trp",
]

AA_1_TO_3: dict[str, str] = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
}

AA_3_TO_1: dict[str, str] = {v: k for k, v in AA_1_TO_3.items()}

CODONS_PER_AA: dict[str, int] = {
    "Leu": 6, "Ser": 6, "Arg": 6,
    "Val": 4, "Pro": 4, "Thr": 4, "Ala": 4, "Gly": 4,
    "Ile": 3,
    "Phe": 2, "Tyr": 2, "His": 2, "Gln": 2, "Asn": 2,
    "Lys": 2, "Asp": 2, "Glu": 2, "Cys": 2,
    "Met": 1, "Trp": 1,
}

_COMPLEMENT_TABLE = str.maketrans("ATGCatgc", "TACGtacg")


def random_dna_sequence(length: int) -> str:
    """Generate a uniform random DNA sequence of the given length."""
    return "".join(random.choice(DNA_BASES) for _ in range(length))


def random_protein_sequence(length: int) -> str:
    """Generate a uniform random amino acid sequence of the given length."""
    amino_acids = list(AA_1_TO_3.keys())
    return "".join(random.choice(amino_acids) for _ in range(length))


def random_protein_with_probs(
    length: int,
    frequencies: dict[str, float] | None = None,
) -> str:
    """Generate a random protein sequence sampled from custom amino acid frequencies."""
    if frequencies is None:
        frequencies = {
            "A": 0.06, "C": 0.04, "D": 0.05, "E": 0.05, "F": 0.05,
            "G": 0.07, "H": 0.03, "I": 0.05, "K": 0.05, "L": 0.05,
            "M": 0.05, "N": 0.05, "P": 0.05, "Q": 0.05, "R": 0.05,
            "S": 0.05, "T": 0.05, "V": 0.05, "W": 0.05, "Y": 0.05,
        }
    amino_acids = list(frequencies.keys())
    probabilities = list(frequencies.values())
    return "".join(np.random.choice(amino_acids, size=length, p=probabilities))


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return sequence.translate(_COMPLEMENT_TABLE)[::-1]


def reading_frames(dna_seq: str) -> list[str]:
    """Return the 6 reading frames (3 forward, 3 reverse-complement) of a DNA sequence."""
    rev_seq = reverse_complement(dna_seq)
    return [dna_seq[i:] for i in range(3)] + [rev_seq[i:] for i in range(3)]


def translate_dna(dna_seq: str, frame: int = 0) -> str:
    """Translate a DNA sequence starting at reading frame 0, 1, or 2."""
    return "".join(
        GENETIC_CODE.get(dna_seq[i : i + 3], "X")
        for i in range(frame, len(dna_seq) - 2, 3)
    )


def find_orfs(
    dna_seq: str,
    find_all: bool = False,
    with_positions: bool = False,
) -> str | tuple[str, int | None, int | None] | list:
    """
    Find open reading frames (ATG ... stop codon) in frame 0 of a DNA sequence.

    Returns the nucleotide sequence without the trailing stop codon, and optionally
    its 0-based [start, end) coordinates.
    """
    orfs_found: list = []

    for i in range(0, len(dna_seq) - 2, 3):
        if dna_seq[i : i + 3] != "ATG":
            continue
        for j in range(i + 3, len(dna_seq) - 2, 3):
            if dna_seq[j : j + 3] in STOP_CODONS:
                orf_seq = dna_seq[i:j]
                result = (orf_seq, i, j) if with_positions else orf_seq
                if not find_all:
                    return result
                orfs_found.append(result)
                break

    if not find_all:
        return ("", None, None) if with_positions else ""
    return orfs_found


def read_fasta_sequences(file_path: str | Path) -> list[str]:
    """Read a FASTA file and return a list of sequence strings."""
    try:
        return [str(record.seq) for record in SeqIO.parse(str(file_path), "fasta")]
    except FileNotFoundError:
        print(f"Error: file '{file_path}' not found.")
        return []
    except Exception as exc:
        print(f"Error reading FASTA file: {exc}")
        return []
