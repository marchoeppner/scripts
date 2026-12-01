# Automated Amplicon Primer Designer (Proof-of-Principle)

A self-calibrating Python proof-of-principle tool that automatically discovers, optimizes, and *in silico* validates clade-specific amplicon primers (and multiplex primer cocktails) from **MIDORI2** organellar gene databases (`COI`, `CYTB`, `12S`/`srRNA`, `16S`/`lrRNA`, etc.) for user-defined sequencing amplicon length layouts.

---

## Features

* **Native MIDORI2 Parsing:** Extracts full taxonomic lineages and NCBI TaxIDs directly from MIDORI2 FASTA headers without requiring external `nodes.dmp` files.
* **Self-Calibrating Gene & Clade Tuning:**
  * Automatically infers full-gene length bounds (L₉₀) from the sequence length distribution to prevent partial fragments from distorting multiple sequence alignments.
  * Subsamples and clusters representative sequences with `VSEARCH` and aligns them using strand-normalized `MAFFT` (`--adjustdirection`).
  * Automatically calibrates degeneracy and Shannon entropy thresholds across tiers based on clade diversity.
* **Dynamic Primer Anchor Discovery:** Evaluates variable primer lengths (`18–24 bp`), enforces a strict 3' clamp, and filters candidates for melting temperature (\(T_m\)), GC content, hairpins, and homodimers via `primer3-py`.
* **Mismatch-Weighted *In Silico* PCR:** Evaluates primer pairs across all sequences in the target clade (allowing `--max-mm` mismatches outside the 3' clamp) and calculates:
  * Overall and span-eligible taxonomic coverage (`AllCov%`, `SpanCov%`)
  * Multi-rank taxonomic resolution (`SpRes%`, `GenRes%`, `FamRes%`)
* **Greedy Set-Cover Primer Cocktails:** Identifies optimal combinations of up to 3 cross-dimer-compatible primer pairs to maximize cumulative taxonomic coverage and resolution.

---

## Repository Structure

```text
primer_finder/
├── run_designer.py       # Main CLI entry point and Greedy Set-Cover cocktail builder
├── midori_utils.py       # MIDORI2 header parser, L90 length filter, VSEARCH & MAFFT wrappers
├── anchor_designer.py    # Conserved anchor scanner, dynamic trimming & Primer3 thermodynamics
├── insilico_pcr.py       # Mismatch-weighted in silico PCR and multi-rank resolution evaluator
├── environment.yml       # Conda environment specification
└── README.md             # This documentation
```

---

## Installation

Create and activate the Conda environment containing all required Python libraries and command-line dependencies (`mafft`, `vsearch`, `primer3-py`, `numpy`, `biopython`):

```bash
conda env create -f environment.yml
conda activate primer-pop
```

---

## Usage

Run `run_designer.py` by providing a MIDORI2 FASTA file, a target clade NCBI TaxID, and your sequencing layout's amplicon size bounds (including primer binding sites):

```bash
python run_designer.py \
  --fasta MIDORI2_UNIQ_NUC_GB260_lrRNA_RAW.fasta \
  --clade-taxid 40674 \
  --rank species \
  --min-amp 100 \
  --max-amp 250 \
  --max-mm 3 \
  --threads 6
```

### CLI Arguments

| Argument | Default | Description |
| :--- | :--- | :--- |
| `--fasta` | *(Required)* | Path to input MIDORI2 FASTA database. |
| `--clade-taxid` | *(Required)* | NCBI TaxID of the broad target clade to amplify (e.g., `40674` for Mammalia). |
| `--rank` | `species` | Taxonomic rank used to evaluate amplification coverage (`root`, `superkingdom`, `phylum`, `class`, `order`, `family`, `genus`, `species`). |
| `--min-amp` | `100` | Minimum total PCR amplicon length in bp (including forward and reverse primers). |
| `--max-amp` | `250` | Maximum total PCR amplicon length in bp (including forward and reverse primers). |
| `--max-deg` | `None` *(auto)* | Optional override for maximum combinatorial primer degeneracy (e.g., `64`). |
| `--max-mm` | `3` | Maximum mismatches allowed per primer during *in silico* PCR (strictly outside the 2-bp 3' clamp). |
| `--threads` | `-1` | Number of CPU threads passed to `MAFFT` (`-1` uses all available cores). |

---

## Output

The script prints two summary tables to standard output:

1. **Top Validated Primer Pairs:** Ranked individual forward/reverse primer pairs showing degeneracy (`Deg(F/R)`), mean melting temperatures (`Tm(F/R)`), mean amplicon length (`Len`), taxonomic coverage (`AllCov%`, `SpanCov%`), and taxonomic resolution across species, genus, and family ranks (`SpRes%`, `GenRes%`, `FamRes%`).
2. **Optimal Multiplex / Set-Cover Primer Cocktail:** Up to 3 complementary primer pairs selected iteratively to maximize cumulative clade coverage (`CumCov%`) and species resolution (`CumSpRes%`).
