# Prokaryotic ORF and Coding-Region Classifier

**Author:** Santiago Wilders Azara

A two-stage sequence analysis pipeline that scans prokaryotic DNA across all six reading frames, extracts Open Reading Frames (ORFs), and classifies each ORF as coding (natural) or non-coding/spurious (artificial) based on peptide length and amino acid composition.

---

## Method Overview

1. **Reference Modeling:**
   - **Natural composition & length:** Derived from the UniProt reference proteome of *Escherichia coli* K-12 (`UP000000625`).
   - **Artificial baseline:** Modeled both empirically (translating uniform random DNA) and analytically using a geometric ORF length distribution $\text{Geom}(3/64)$ (expected length $21.3\text{ aa}$) and codon-count conditional probabilities ($|C_{aa}|/61$).
2. **Threshold Optimization:**
   - Optimal decision thresholds are selected on an independent proteome (*Bacillus subtilis* 168, `UP000001570`) by maximizing Youden's $J$ statistic ($\text{TPR} - \text{FPR}$).
   - **Length threshold:** $\ge 69\text{ aa}$ (Sensitivity `0.958`, Specificity `0.937`).
   - **Composition threshold (single-sequence RMSE):** $\le 0.0335$ (Sensitivity `0.884`, Specificity `0.902`).
3. **Two-Stage Genome Scanner (`scan_orfs`):**
   - Extracts all ORFs across the 3 forward and 3 reverse-complement reading frames.
   - Filters short ORFs by length first, then evaluates amino acid composition RMSE against the *E. coli* reference.
   - Evaluates predictions against annotated GenBank CDS intervals using a strand-sorted `bisect` index (counting a CDS as detected at $\ge 50\%$ overlap).

---

## Project Structure

```text
prokaryotic-orf-classifier/
├── README.md
├── environment.yml
├── .gitignore
├── data/
│   ├── genomes/
│   │   ├── B_Subtilis_168.gbff          # Bacillus subtilis subsp. subtilis str. 168 (AL009126.3)
│   │   ├── E_Coli_Sakai.gbff            # Escherichia coli O157:H7 str. Sakai (BA000007.3)
│   │   └── S_Typhimurium_LT2.gbff       # Salmonella enterica serovar Typhimurium LT2 (AE006468.2)
│   └── proteomes/
│       ├── UP000000625_83333.fasta      # E. coli K-12 reference proteome (UniProt)
│       └── uniprotkb_proteome_UP000001570_2026_08_18.fasta  # B. subtilis 168 proteome (UniProt)
├── notebooks/
│   └── orf_coding_classifier.ipynb      # Full analysis, threshold calibration, and genome evaluation
└── src/
    ├── __init__.py
    ├── sequences.py                     # Sequence generators, 6-frame extraction, translation, ORF search, FASTA I/O
    ├── distributions.py                 # Amino acid frequencies, RMSE, theoretical & empirical plots
    ├── classifier.py                    # Threshold optimization, 2-stage peptide classifier, 6-frame scanner
    └── evaluation.py                    # GenBank parser, interval-indexed evaluator, confusion matrix
```

---

## Environment Setup

### Option A: Conda (recommended)

Create and activate the Python 3.13 environment defined in [`environment.yml`](environment.yml):

```bash
conda env create -f environment.yml
conda activate prokaryotic-orf-classifier
```

### Option B: Without Conda

Requires Python 3.13+ with the following packages installed (`numpy~=2.2`, `matplotlib~=3.10`, `seaborn~=0.13`, `biopython~=1.85`, `jupyterlab~=4.3`):

```bash
pip install "numpy~=2.2" "matplotlib~=3.10" "seaborn~=0.13" "biopython~=1.85" "jupyterlab~=4.3"
```

### Run the notebook

From the repository root:

```bash
jupyter lab notebooks/orf_coding_classifier.ipynb
```

---

## Key Results (Two-Stage Scanner)

Evaluated with `length_threshold = 69` and `rmse_threshold = 0.0335` against GenBank CDS annotations:

| Genome | RMSE Threshold | Sensitivity | Specificity | Precision |
| :--- | :---: | :---: | :---: | :---: |
| *E. coli* O157:H7 str. Sakai | `0.0335` | `0.923` | `0.900` | `0.232` |
| *B. subtilis* str. 168 | `0.0335` | `0.843` | `0.929` | `0.265` |
| *S. Typhimurium* LT2 | `0.0335` | `0.939` | `0.892` | `0.224` |
| *S. Typhimurium* LT2 (strict) | `0.0100` | `0.036` | `1.000` | `0.856` |

### Main Takeaway & Next Steps

Sensitivity and specificity are consistently high across prokaryotic genomes, while precision remains below 30% under the default threshold because real non-coding regions do not follow uniform random DNA statistics and exhibit their own compositional biases. Potential improvements include:
- **Iterative bootstrapping:** Use a strict initial RMSE threshold (where precision reaches `0.856`) to extract a high-purity seed set of coding genes from an unannotated genome, recompute organism-specific frequencies and thresholds, and iterate.
- **Dual-reference scoring:** Model both coding and non-coding amino acid distributions and score each ORF against both references.
