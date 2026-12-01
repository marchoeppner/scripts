import itertools
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import primer3
from Bio import SeqIO

from midori_utils import parse_midori_header

IUPAC_MAP = {
    frozenset(["A"]): "A", frozenset(["C"]): "C", frozenset(["G"]): "G", frozenset(["T"]): "T",
    frozenset(["A", "G"]): "R", frozenset(["C", "T"]): "Y", frozenset(["G", "C"]): "S",
    frozenset(["A", "T"]): "W", frozenset(["G", "T"]): "K", frozenset(["A", "C"]): "M",
    frozenset(["C", "G", "T"]): "B", frozenset(["A", "G", "T"]): "D",
    frozenset(["A", "C", "T"]): "H", frozenset(["A", "C", "G"]): "V",
    frozenset(["A", "C", "G", "T"]): "N",
}
IUPAC_REV = {v: k for k, v in IUPAC_MAP.items()}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def try_design_primer_at_slice(
    sub_matrix: np.ndarray,
    is_reverse: bool,
    min_freq: float,
    max_degeneracy: int,
    clamp_len: int = 2,
):
    if is_reverse:
        rev_cols = sub_matrix[:, ::-1]
        primer_chars = [
            [b.translate(COMPLEMENT) for b in rev_cols[:, col_idx] if b in "ACGT"]
            for col_idx in range(rev_cols.shape[1])
        ]
    else:
        primer_chars = [
            [b for b in sub_matrix[:, col_idx] if b in "ACGT"]
            for col_idx in range(sub_matrix.shape[1])
        ]

    iupac_seq = []
    degeneracy = 1
    p_len = len(primer_chars)

    for pos, bases in enumerate(primer_chars):
        counts = Counter(bases)
        if not counts:
            return None
        total = sum(counts.values())
        if pos >= p_len - clamp_len:
            iupac_seq.append(counts.most_common(1)[0][0])
        else:
            kept = frozenset(b for b, c in counts.items() if (c / total) >= min_freq)
            if not kept:
                kept = frozenset([counts.most_common(1)[0][0]])
            degeneracy *= len(kept)
            if degeneracy > max_degeneracy:
                return None
            iupac_seq.append(IUPAC_MAP[kept])

    primer_str = "".join(iupac_seq)
    pools = [list(IUPAC_REV[ch]) for ch in primer_str]
    variants = ["".join(p) for p in itertools.product(*pools)]

    thermo_kwargs = {"mv_conc": 50.0, "dv_conc": 1.5, "dntp_conc": 0.2, "dna_conc": 250.0}
    tms, homodimers, hairpins = [], [], []
    for var in variants:
        tms.append(primer3.calc_tm(var, **thermo_kwargs))
        homodimers.append(primer3.calc_homodimer(var, **thermo_kwargs).dg)
        hairpins.append(primer3.calc_hairpin(var, **thermo_kwargs).dg)

    mean_tm = float(np.mean(tms))
    if not (50.0 <= mean_tm <= 67.0):
        return None
    if min(homodimers) < -10000 or min(hairpins) < -10000:
        return None

    return {
        "seq": primer_str,
        "degeneracy": degeneracy,
        "mean_tm": round(mean_tm, 1),
        "variants": variants,
    }


def discover_conserved_anchors(
    aligned_fasta: Path,
    eval_rank: str,
    min_amp: int,
    max_amp: int,
    user_max_deg: int = None,
):
    records = list(SeqIO.parse(aligned_fasta, "fasta"))
    taxids = [parse_midori_header(r.id)["rank_taxids"][eval_rank] for r in records]
    aln_matrix = np.array([list(str(r.seq).upper()) for r in records], dtype="U1")
    n_seqs, aln_len = aln_matrix.shape
    print(f"      Alignment dimensions: {n_seqs} sequences x {aln_len} bp")

    entropies = np.zeros(aln_len)
    gap_fracs = np.zeros(aln_len)
    for col in range(aln_len):
        col_bases = aln_matrix[:, col]
        gap_fracs[col] = np.sum(col_bases == "-") / n_seqs
        valid = col_bases[col_bases != "-"]
        if len(valid) > 0:
            _, counts = np.unique(valid, return_counts=True)
            probs = counts / len(valid)
            entropies[col] = -np.sum(probs * np.log2(probs))

    n_unique_taxa = len(set(taxids))
    auto_cap = 512 if n_unique_taxa > 5000 else (128 if n_unique_taxa > 300 else 32)
    base_max_deg = user_max_deg if user_max_deg is not None else auto_cap
    calibration_tiers = [
        {"min_freq": 0.12, "max_deg": base_max_deg, "max_entropy": 1.15},
        {"min_freq": 0.08, "max_deg": max(base_max_deg, 256), "max_entropy": 1.35},
        {"min_freq": 0.05, "max_deg": max(base_max_deg, 512), "max_entropy": 1.55},
    ]

    primer_lengths = [18, 20, 21, 22, 24]
    valid_pairs = []

    for tier_idx, tier in enumerate(calibration_tiers):
        fwd_anchors, rev_anchors = [], []

        for start in range(0, aln_len - 24):
            if np.percentile(gap_fracs[start : start + 18], 90) > 0.05 or np.max(gap_fracs[start : start + 18]) > 0.15:
                continue

            best_f, best_r = None, None
            for p_len in primer_lengths:
                end = start + p_len
                if end > aln_len or np.max(gap_fracs[start:end]) > 0.15:
                    continue
                if np.mean(entropies[start:end]) > tier["max_entropy"]:
                    continue

                f_cand = try_design_primer_at_slice(
                    aln_matrix[:, start:end], is_reverse=False,
                    min_freq=tier["min_freq"], max_degeneracy=tier["max_deg"]
                )
                if f_cand and (best_f is None or abs(f_cand["mean_tm"] - 60.0) < abs(best_f["mean_tm"] - 60.0)):
                    best_f = {**f_cand, "start": start, "end": end}

                r_cand = try_design_primer_at_slice(
                    aln_matrix[:, start:end], is_reverse=True,
                    min_freq=tier["min_freq"], max_degeneracy=tier["max_deg"]
                )
                if r_cand and (best_r is None or abs(r_cand["mean_tm"] - 60.0) < abs(best_r["mean_tm"] - 60.0)):
                    best_r = {**r_cand, "start": start, "end": end}

            if best_f:
                fwd_anchors.append(best_f)
            if best_r:
                rev_anchors.append(best_r)

        seen_coords = set()
        for f in fwd_anchors:
            for r in rev_anchors:
                if r["start"] <= f["end"] + 15:
                    continue
                msa_span = r["end"] - f["start"]
                if msa_span < min_amp * 0.8 or msa_span > max_amp * 2.5:
                    continue
                if abs(f["mean_tm"] - r["mean_tm"]) > 5.0:
                    continue

                slice_block = aln_matrix[:, f["start"] : r["end"]]
                ungapped_lens = [
                    int(np.sum(slice_block[i] != "-"))
                    for i in range(n_seqs)
                    if np.sum(slice_block[i, : (f["end"] - f["start"])] != "-") >= len(f["seq"]) - 2
                    and np.sum(slice_block[i, -(r["end"] - r["start"]) :] != "-") >= len(r["seq"]) - 2
                ]
                if not ungapped_lens:
                    continue
                med_amp_len = float(np.median(ungapped_lens))
                if not (min_amp <= med_amp_len <= max_amp):
                    continue

                core_slice = aln_matrix[:, f["end"] : r["start"]]
                taxid_to_haps = defaultdict(set)
                all_haps = set()
                for row_idx in range(n_seqs):
                    hap = "".join(core_slice[row_idx]).replace("-", "")
                    if len(hap) >= 15:
                        taxid_to_haps[taxids[row_idx]].add(hap)
                        all_haps.add(hap)

                res_ratio = len(all_haps) / max(1, len(taxid_to_haps))
                deg_penalty = 0.05 * np.log2(f["degeneracy"] * r["degeneracy"])
                pair_score = res_ratio - deg_penalty

                coord_key = (f["seq"], r["seq"])
                if coord_key not in seen_coords:
                    seen_coords.add(coord_key)
                    valid_pairs.append({
                        "score": pair_score,
                        "fwd": f,
                        "rev": r,
                        "med_amp_len": med_amp_len,
                    })

        if len(valid_pairs) >= 15:
            print(f"      Auto-calibrated at Tier {tier_idx + 1} (min_freq={tier['min_freq']}, max_deg={tier['max_deg']}): found {len(valid_pairs)} candidate pairs.")
            break
        elif tier_idx < len(calibration_tiers) - 1:
            print(f"      Tier {tier_idx + 1} yielded {len(valid_pairs)} pairs; relaxing thresholds...")

    valid_pairs.sort(key=lambda x: x["score"], reverse=True)
    diverse_pairs, used_regions = [], []
    for p in valid_pairs:
        region = (p["fwd"]["start"] // 15, p["rev"]["start"] // 15)
        if region not in used_regions:
            used_regions.append(region)
            diverse_pairs.append(p)
        if len(diverse_pairs) >= 25:
            break

    return diverse_pairs
