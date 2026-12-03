import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio import SeqIO

RANK_ORDER = ["root", "superkingdom", "phylum", "class", "order", "family", "genus", "species"]
RANK_INDEX = {name: idx for idx, name in enumerate(RANK_ORDER)}


def parse_midori_header(header: str) -> dict:
    """Parses MIDORI2 FASTA headers (handling MAFFT _R_ strand prefixes)."""
    clean_header = header[3:] if header.startswith("_R_") else header
    acc, lineage_str = clean_header.split("###", 1)
    tokens = lineage_str.split(";")
    rank_taxids = {}
    all_taxids = set()

    for rank_name, idx in RANK_INDEX.items():
        if idx < len(tokens):
            tok = tokens[idx]
            name, taxid_str = tok.rsplit("_", 1)
            taxid = int(taxid_str)
            if taxid > 0 and name.lower() != "na":
                rank_taxids[rank_name] = taxid
                all_taxids.add(taxid)


    return {
        "acc": acc,
        "all_taxids": all_taxids,
        "rank_taxids": rank_taxids,
    }


def filter_and_subsample(
    fasta_path: Path,
    target_clade_taxid: int,
    eval_rank: str,
    max_seqs_per_taxid: int,
    work_dir: Path,
):
    """
    Filters FASTA to target clade, deduplicates identical (TaxID, seq) pairs,
    extracts the dominant overlapping locus via VSEARCH, and builds centroids for MSA.
    """
    all_records = list()
    by_taxid = defaultdict(list)
    seen_taxid_seqs = set()

    for rec in SeqIO.parse(fasta_path, "fasta"):
        meta = parse_midori_header(rec.id)
        if target_clade_taxid not in meta["all_taxids"]:
            continue
        if eval_rank not in meta["rank_taxids"]:
            continue
        seq_str = str(rec.seq).upper().replace("U", "T")
        if set(seq_str) - {"A", "C", "G", "T"}:
            continue
        eval_taxid = meta["rank_taxids"][eval_rank]

        # Skip exact duplicate sequences within the same TaxID to speed up in silico PCR
        dedup_key = (eval_taxid, seq_str)
        if dedup_key in seen_taxid_seqs:
            continue
        seen_taxid_seqs.add(dedup_key)

        entry = (rec.id, eval_taxid, meta["rank_taxids"], seq_str)
        all_records.append(entry)
        by_taxid[eval_taxid].append(entry)

    if not all_records:
        raise ValueError(f"No valid sequences found for TaxID {target_clade_taxid}")

    lengths = np.array([len(seq) for _, _, _, seq in all_records])
    # Use 90th percentile (L90) so abundant ~530 bp Sanger fragments don't exclude full-length ~1,600 bp 16S genes
    l90 = float(np.percentile(lengths, 90))
    min_msa_len = max(200, int(0.80 * l90))
    max_msa_len = int(1.20 * l90)
    print(f"      Auto-calibrated MSA gene length window: {min_msa_len}-{max_msa_len} bp (L90={int(l90)} bp)")

    subsampled_fasta = work_dir / "subsampled.fa"
    written = 0
    with open(subsampled_fasta, "w") as out:
        for taxid, entries in by_taxid.items():
            ideal = [e for e in entries if min_msa_len <= len(e) <= max_msa_len]
            if not ideal:
                continue
            entries_sorted = sorted(ideal, key=lambda x: len(x), reverse=True)
            for acc, _, _, seq in entries_sorted[:max_seqs_per_taxid]:
                out.write(f">{acc}\n{seq}\n")
                written += 1

    if written < 10:
        with open(subsampled_fasta, "w") as out:
            for taxid, entries in by_taxid.items():
                entries_sorted = sorted(entries, key=lambda x: len(x), reverse=True)
                for acc, _, _, seq in entries_sorted[:max_seqs_per_taxid]:
                    out.write(f">{acc}\n{seq}\n")
                    written += 1

    # Step A: Cluster at 65% ID to group overlapping homologous regions (e.g., 5' Folmer vs 3' CO1)
    clusters_prefix = work_dir / "cluster_"
    subprocess.run(
        [
            "vsearch", "--cluster_fast", str(subsampled_fasta),
            "--id", "0.65", "--query_cov", "0.70", "--clusters", str(clusters_prefix),
            "--maxaccepts", "1", "--maxrejects", "8", "--quiet"
        ],
        check=True,
    )

    # Pick the largest homologous cluster (cluster_0 is always the largest in VSEARCH)
    largest_cluster = work_dir / "cluster_0"
    if not largest_cluster.exists():
        raise ValueError("VSEARCH clustering produced no clusters.")

    # Step B: Cluster the dominant locus at 88% ID and select top 300 centroids for fast MSA
    raw_centroids = work_dir / "raw_centroids.fa"
    subprocess.run(
        [
            "vsearch", "--cluster_fast", str(largest_cluster),
            "--id", "0.88", "--centroids", str(raw_centroids),
            "--maxaccepts", "1", "--maxrejects", "16", "--quiet"
        ],
        check=True,
    )

    centroid_records = sorted(
        SeqIO.parse(raw_centroids, "fasta"),
        key=lambda r: len(r.seq),
        reverse=True,
    )[:300]
    centroids_fasta = work_dir / "centroids.fa"
    SeqIO.write(centroid_records, centroids_fasta, "fasta")
    print(f"      Subsampled {written} sequences -> selected {len(centroid_records)} overlapping centroids for MSA.")
    return all_records, by_taxid, centroids_fasta


def run_mafft(input_fasta: Path, work_dir: Path, threads: int = -1) -> Path:
    aligned_fasta = work_dir / "aligned.fa"
    with open(aligned_fasta, "w") as out:
        subprocess.run(
            [
                "mafft", "--thread", str(threads),
                "--adjustdirection",
                "--retree", "2", "--maxiterate", "2",
                "--quiet", str(input_fasta)
            ],
            stdout=out,
            check=True,
        )
    return aligned_fasta
