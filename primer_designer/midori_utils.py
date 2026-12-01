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
            _, taxid_str = tok.rsplit("_", 1)
            taxid = int(taxid_str)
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
    """Filters FASTA to target clade and auto-calibrates MSA length bounds from L90."""
    all_records = []
    by_taxid = defaultdict(list)

    for rec in SeqIO.parse(fasta_path, "fasta"):
        meta = parse_midori_header(rec.id)
        if target_clade_taxid not in meta["all_taxids"]:
            continue
        seq_str = str(rec.seq).upper().replace("U", "T")
        if set(seq_str) - {"A", "C", "G", "T"}:
            continue
        eval_taxid = meta["rank_taxids"][eval_rank]
        entry = (rec.id, eval_taxid, meta["rank_taxids"], seq_str)
        all_records.append(entry)
        by_taxid[eval_taxid].append(entry)

    if not all_records:
        raise ValueError(f"No valid sequences found for TaxID {target_clade_taxid}")

    lengths = np.array([len(r[3]) for r in all_records])
    l90 = float(np.percentile(lengths, 90))
    min_msa_len = max(200, int(0.75 * l90))
    max_msa_len = int(1.15 * l90)
    print(f"      Auto-calibrated MSA gene length window: {min_msa_len}-{max_msa_len} bp (L90={int(l90)} bp)")

    subsampled_fasta = work_dir / "subsampled.fa"
    written = 0
    with open(subsampled_fasta, "w") as out:
        for taxid, entries in by_taxid.items():
            ideal = [e for e in entries if min_msa_len <= len(e[3]) <= max_msa_len]
            if not ideal:
                continue
            entries_sorted = sorted(ideal, key=lambda x: len(x[3]), reverse=True)
            for acc, _, _, seq in entries_sorted[:max_seqs_per_taxid]:
                out.write(f">{acc}\n{seq}\n")
                written += 1

    if written < 10:
        with open(subsampled_fasta, "w") as out:
            for taxid, entries in by_taxid.items():
                entries_sorted = sorted(entries, key=lambda x: len(x[3]), reverse=True)
                for acc, _, _, seq in entries_sorted[:max_seqs_per_taxid]:
                    out.write(f">{acc}\n{seq}\n")
                    written += 1

    cluster_id = "0.90" if len(by_taxid) > 500 else "0.95"
    centroids_fasta = work_dir / "centroids.fa"
    subprocess.run(
        [
            "vsearch", "--cluster_fast", str(subsampled_fasta),
            "--id", cluster_id, "--centroids", str(centroids_fasta), "--quiet"
        ],
        check=True,
    )
    centroid_count = sum(1 for _ in SeqIO.parse(centroids_fasta, "fasta"))
    print(f"      Subsampled {written} sequences -> clustered at {cluster_id} ID to {centroid_count} centroids.")
    return all_records, by_taxid, centroids_fasta


def run_mafft(input_fasta: Path, work_dir: Path, threads: int = -1) -> Path:
    aligned_fasta = work_dir / "aligned.fa"
    with open(aligned_fasta, "w") as out:
        subprocess.run(
            ["mafft", "--thread", str(threads), "--adjustdirection", "--auto", "--quiet", str(input_fasta)],
            stdout=out,
            check=True,
        )
    return aligned_fasta
