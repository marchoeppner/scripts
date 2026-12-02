# Automated Amplicon Primer Designer (Proof-of-Principle)

A self-calibrating Python proof-of-principle tool that automatically discovers, optimizes, and *in silico* validates clade-specific amplicon primers (and multiplex primer cocktails) from **MIDORI2** organellar gene databases (`COI`, `CYTB`, `12S`/`srRNA`, `16S`/`lrRNA`, etc.) for user-defined sequencing amplicon length layouts.

---

## Features

* **Native MIDORI2 Parsing:** Extracts full taxonomic lineages and NCBI TaxIDs directly from MIDORI2 FASTA headers without requiring external `nodes.dmp` files.
* **Self-Calibrating Gene & Clade Tuning:**
  * Automatically infers full-gene length bounds (L₉₀) from the sequence length distribution to prevent partial fragments from distorting multiple sequence alignments.
  * Subsamples and clusters representative sequences with `VSEARCH` and aligns them using strand-normalized `MAFFT` (`--adjustdirection`).
  * Automatically calibrates degeneracy and Shannon entropy thresholds across tiers based on clade diversity.
* **Dynamic Primer Anchor Discovery:** Evaluates configurable primer lengths (`18–28 bp` by default), enforces a strict 3' clamp with 3'-weighted conservation, deduplicates overlapping loci, and filters candidates for melting temperature (\(T_m\)), GC content, hairpins, and homodimers via `primer3-py`.
* **Vectorized Mismatch-Weighted *In Silico* PCR:** Evaluates primer pairs across all sequences in the target clade using 4-bit IUPAC bitmask matching (allowing `--max-mm` mismatches outside the 3' clamp) and calculates:
  * Overall and span-eligible taxonomic coverage (`AllCov%`, `SpanCov%`)
  * Multi-rank taxonomic resolution (`SpRes%`, `GenRes%`, `FamRes%`)
* **Greedy Set-Cover Primer Cocktails:** Identifies optimal combinations of up to 3 cross-dimer-compatible primer pairs to maximize cumulative taxonomic coverage and resolution.
* **Downstream Benchmarking Exports:** Automatically generates full ranked TSV tables, FASTA primer pairs, multiplex cocktail summaries, and ready-to-run [BarBeQuE](https://github.com) samplesheets.

---

## Repository Structure

```text
primer_finder/
├── run_designer.py       # Main CLI entry point, Greedy Set-Cover builder & TSV/FASTA exporter
├── midori_utils.py       # MIDORI2 header parser, L90 length filter, VSEARCH & MAFFT wrappers
├── anchor_designer.py    # 3'-weighted conserved anchor scanner, locus deduplicator & Primer3 QC
├── insilico_pcr.py       # Bitmask-vectorized in silico PCR and multi-rank resolution evaluator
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
  --fasta MIDORI2_UNIQ_NUC_GB260_CYTB_RAW.fasta \
  --clade-taxid 40674 \
  --rank species \
  --min-amp 300 \
  --max-amp 500 \
  --min-primer-len 24 \
  --max-primer-len 27 \
  --max-mm 3 \
  --out-prefix cytb_mammals \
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
| `--min-primer-len` | `18` | Minimum candidate primer length in bp. |
| `--max-primer-len` | `28` | Maximum candidate primer length in bp. |
| `--max-deg` | `None` *(auto)* | Optional override for maximum combinatorial primer degeneracy (e.g., `128`, `512`). |
| `--max-mm` | `3` | Maximum mismatches allowed per primer during *in silico* PCR (strictly outside the 2-bp 3' clamp). |
| `--out-prefix` | `primer_results` | Output file prefix for exported TSV and FASTA files. |
| `--top-n` | `25` | Number of top-ranked primer pairs written to `<out-prefix>_primers.fasta` and `<out-prefix>_barbeque.tsv`. |
| `--threads` | `-1` | Number of CPU threads used for `MAFFT` and parallel *in silico* PCR (`-1` uses all available cores). |

---

## Output

In addition to printing summary tables to standard output, the script exports four files using `--out-prefix`:

1. **`<out-prefix>_pairs.tsv`:** Tab-separated table of all validated primer pairs ranked by span coverage and taxonomic resolution (`rank`, `pair_id`, `fwd_seq`, `rev_seq`, `fwd_len`, `rev_len`, `fwd_deg`, `rev_deg`, `fwd_tm`, `rev_tm`, `mean_amp_len`, `all_cov_pct`, `span_cov_pct`, `sp_res_pct`, `gen_res_pct`, `fam_res_pct`).
2. **`<out-prefix>_barbeque.tsv`:** Ready-to-use samplesheet for [BarBeQuE](https://github.com) (`primer`, `fwd`, `rev`, `min`, `max`) for the top `--top-n` pairs, with `min` and `max` automatically adjusted to reflect insert lengths after removing forward and reverse primer binding sites.
3. **`<out-prefix>_primers.fasta`:** Paired forward (`>pair_001_F`) and reverse (`>pair_001_R`) primer sequences in FASTA format for the top `--top-n` pairs, annotated with $T_m$, degeneracy, coverage, and species resolution.
4. **`<out-prefix>_cocktail.tsv`:** Summary of up to 3 complementary primer pairs selected via greedy set-cover to maximize cumulative clade coverage (`cum_cov_pct`) and species resolution (`cum_sp_res_pct`).
