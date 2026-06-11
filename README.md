# Circular DNA Calibration

Anchor-based algorithm for rotating circular DNA sequences to a canonical start point before multiple sequence alignment.

---

## Background

Circular DNA molecules — viral genomes, mitochondrial DNA, plasmids — have no inherent start position. When stored in databases, each record may begin at an arbitrary position on the circle. This breaks standard sequence alignment:

> Two *identical* circular sequences that happen to start at different positions will look completely unrelated to a standard aligner.

**Example:**  `ATCGATCG` and `CGATCGAT` are the same molecule, but a naive aligner sees 0% identity.

Before multiple sequence alignment (MSA) can be performed meaningfully, all copies of the same circular genome must be **rotated to a shared canonical start point**. This process is called **calibration**.

---

## The Algorithm

### Step 1 — Choose anchor length k
```
k = min(35, shortest_genome_length // 2)
```
A larger k gives a more specific anchor; a smaller k tolerates more mutations.

### Step 2 — Extract the anchor
Treat the reference genome as circular (double the string), then take the **lexicographically smallest k-mer** as the anchor. This is a deterministic, biology-agnostic choice that is consistent across all copies of the genome.

### Step 3 — Rotate each query to match the anchor
For each query sequence, slide a k-mer window around the full circle and find the position whose k-mer has the **smallest Levenshtein (edit) distance** to the anchor. Rotate the sequence so that position becomes index 0.

Fuzzy matching with edit distance makes the algorithm robust to point mutations: even if the anchor region has evolved slightly, the algorithm still finds the best-matching position.

### Early stopping
The distance computation uses an early-stopping threshold (`limit ≈ k × 0.45`), so windows that are clearly too dissimilar are skipped cheaply. This keeps the algorithm practical on real genome sizes.

---

## Validation Study

The algorithm was evaluated in four experiments. Full details and visualizations are in the notebook `circular_dna_calibration_pipeline.ipynb`.

### Experiment 1 — Exact rotations (synthetic)
20 rotations of a 200 bp synthetic sequence.
- **Result:** 100% of sequences align to identical outputs after calibration. Distance to reference drops from 88–200 to **0** for every sequence.

### Experiment 2 — Rotations + point mutations (synthetic)
30 sequences per mutation rate (0–50%), each independently rotated.

| Mutation rate | Optimal-index rate | Mean distance before | Mean distance after |
|:---:|:---:|:---:|:---:|
| 0%  | 100% | ~90  | 0   |
| 5%  | 100% | ~95  | 10  |
| 10% | 100% | ~100 | 20  |
| 20% | 100% | ~100 | 40  |
| 30% | ~85% | ~85  | 57  |
| 50% | ~60% | ~110 | 100 |

**Key finding:** The algorithm consistently reduces alignment distance up to ~25% mutation rate with full reliability. At 50%, sequences are nearly random so calibration provides diminishing returns — but never makes alignment *worse*.

### Experiment 3 — Real genome (PCV2, *Porcine Circovirus type 2*)
Reference genome: NCBI accession `NC_005148.1` (~1,768 bp).
- Exact rotations test: **100% accuracy** — all 5 rotations align perfectly.
- Mutation test: Calibration consistently reduces distance to reference at all tested mutation rates. One failure observed at 40% mutation — an extremely high rate beyond typical biological divergence.

*Note: PCV2 is a real circular ssDNA virus. Mutation rates of 5–15% are biologically realistic for comparative genomics. The algorithm performs reliably in that range.*

### Experiment 4 — Gene family (evolutionary divergence)
Sequences from the COX1 mitochondrial gene were fetched from NCBI and subjected to **segment-swap mutations** (replacing contiguous blocks with donor sequences) to simulate evolutionary divergence.

- Swap rates of 0–20% produced calibration quality comparable to point mutations at equivalent rates.
- At 30–50% swap, the algorithm still improved alignment for the majority of sequences.
- This confirms the approach generalizes beyond synthetic data to real evolutionary patterns.

---

## Conclusions

1. **Circular DNA requires calibration before MSA.** Without rotation to a common start, even identical sequences appear unrelated.

2. **The anchor-based approach is accurate and deterministic.** Using the lexicographically smallest k-mer as the anchor requires no biological annotation and produces consistent results.

3. **Levenshtein-based fuzzy matching provides mutation tolerance.** The algorithm works reliably up to ~25% mutation rate, which covers the biologically relevant range for comparative genomics of circular genomes.

4. **Performance degrades gracefully.** At high mutation rates (>30%), calibration still tends to help or is neutral — it never actively worsens alignment.

5. **Validated on real biology.** PCV2 results mirror synthetic results, confirming the algorithm is not overfitted to simulated data.

---

## Repository Structure

```
circular_dna_aligner/
├── README.md                                 # This file
├── circular_dna_calibration_pipeline.ipynb  # Full study notebook
└── service/
    ├── aligner.py                            # Standalone aligner module + CLI
    └── requirements.txt                      # Python dependencies
```

---

## Usage

### As a Python library

```python
from service.aligner import calibrate_genomes

sequences = [
    ("reference", "ATCGATCGATCGATCG"),
    ("query_1",   "CGATCGATCGATCGAT"),   # rotated by 2
    ("query_2",   "GATCGATCGATCGATC"),   # rotated by 3
]

calibrated = calibrate_genomes(sequences)
for seq_id, seq in calibrated:
    print(f"{seq_id}: {seq}")
```

### As a command-line tool

```bash
# Align all sequences in a FASTA file
python service/aligner.py --input my_genomes.fasta --output calibrated.fasta

# Specify which sequence to use as reference
python service/aligner.py --input my_genomes.fasta --output calibrated.fasta --reference-id NC_005148.1

# Quick inline test
python service/aligner.py --reference ATCGATCG --query CGATCGAT
```

### Installation

```bash
pip install -r service/requirements.txt
```

The core algorithm (`calibrate_genomes`, `string_distance`) has no external dependencies — only standard Python. `biopython` is needed only for the NCBI sequence fetching in the notebook.

---

## Biological Context

This project was developed as part of **Exercise 3** of the *Computational Tools in Biology* course at Tel Aviv University.

The broader pipeline of which calibration is a component:
1. **Read** circular sequences from FASTA
2. **Calibrate** — rotate to canonical start *(this project)*
3. **MSA** — multiple sequence alignment using the center-star method
4. **PSSM** — build position-specific scoring matrix to identify conserved vs. variable regions

The test case (PCV2) was chosen because it is a well-characterized small circular ssDNA virus with publicly available reference and variant sequences on NCBI.
