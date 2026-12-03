import itertools
import random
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

BASE_TO_MASK = {
    "A": 1, "C": 2, "G": 4, "T": 8,
    "R": 5, "Y": 10, "S": 6, "W": 9, "K": 12, "M": 3,
    "B": 14, "D": 13, "H": 11, "V": 7, "N": 15,
    "-": 0,
}


def _sample_variants(primer_str: str, max_samples: int = 64) -> list[str]:
    pools = [list(IUPAC_REV[ch]) for ch in primer_str]
    total_deg = 1
    for p in pools:
        total_deg *= len(p)

    if total_deg <= max_samples:
        return ["".join(p) for p in itertools.product(*pools)]

    at_order = {"A": 0, "T": 1, "C": 2, "G": 3}
    gc_order = {"G": 0, "C": 1, "A": 2, "T": 3}
    min_tm_var = "".join(sorted(p, key=lambda b: at_order[b])[0] for p in pools)
    max_tm_var = "".join(sorted(p, key=lambda b: gc_order[b])[0] for p in pools)

    rng = random.Random(42)
    sampled = {min_tm_var, max_tm_var}
    while len(sampled) < max_samples:
        sampled.add("".join(rng.choice(p) for p in pools))
    return list(sampled)


def _compute_binding_mask(
    sub_matrix: np.ndarray,
    primer_str: str,
    is_reverse: bool,
    max_mm: int = 3,
    clamp_len: int = 1,
) -> np.ndarray:
    if is_reverse:
        rev_slice = sub_matrix[:, ::-1]
        oriented = np.vectorize(lambda b: b.translate(COMPLEMENT))(rev_slice)
    else:
        oriented = sub_matrix

    seq_masks = np.vectorize(lambda b: BASE_TO_MASK.get(b, 0))(oriented)
    primer_masks = np.array([BASE_TO_MASK[ch] for ch in primer_str], dtype=np.int32)

    matches = (seq_masks & primer_masks[None, :]) > 0
    mismatches = ~matches

    clamp_no_gap = np.all(seq_masks[:, -clamp_len:] > 0, axis=1)
    clamp_ok = np.all(matches[:, -clamp_len:], axis=1)
    body_mm = np.sum(mismatches[:, :-clamp_len], axis=1)

    return clamp_no_gap & clamp_ok & (body_mm <= max_mm)


def try_design_primer_at_slice(
    sub_matrix: np.ndarray,
    is_reverse: bool,
    min_freq: float,
    max_degeneracy: int,
    max_mm: int = 3,
    clamp_len: int = 1,
):
    n_rows = sub_matrix.shape[0]
    col_gap_fracs = np.sum(sub_matrix == "-", axis=0) / n_rows
    keep_cols = col_gap_fracs <= 0.50
    if np.sum(keep_cols) < 18:
        return None
    clean_matrix = sub_matrix[:, keep_cols]

    if is_reverse:
        rev_cols = clean_matrix[:, ::-1]
        primer_chars = [
            [b.translate(COMPLEMENT) for b in rev_cols[:, col_idx] if b in "ACGT"]
            for col_idx in range(rev_cols.shape[1])
        ]
    else:
        primer_chars = [
            [b for b in clean_matrix[:, col_idx] if b in "ACGT"]
            for col_idx in range(clean_matrix.shape[1])
        ]

    iupac_seq = []
    degeneracy = 1
    p_len = len(primer_chars)
    three_prime_core = 12

    for pos, bases in enumerate(primer_chars):
        counts = Counter(bases)
        if not counts:
            return None
        total = sum(counts.values())

        if pos >= p_len - clamp_len:
            iupac_seq.append(counts.most_common(1)[0][0])
        else:
            pos_freq = min_freq * 1.25 if pos >= (p_len - three_prime_core) else min_freq * 0.80
            kept = frozenset(b for b, c in counts.items() if (c / total) >= pos_freq)
            if not kept:
                kept = frozenset([counts.most_common(1)[0][0]])
            if pos >= (p_len - 8) and len(kept) > 2:
                kept = frozenset(b for b, _ in counts.most_common(2))
            if degeneracy * len(kept) > max_degeneracy:
                kept = frozenset([counts.most_common(1)[0][0]])
            degeneracy *= len(kept)
            iupac_seq.append(IUPAC_MAP[kept])

    primer_str = "".join(iupac_seq)

    if "N" in primer_str or sum(ch in "HBDV" for ch in primer_str) > 2:
        return None
    if any(b * 6 in primer_str for b in "ACGT") or sum(ch in "ATW" for ch in primer_str) / p_len > 0.65:
        return None

    variants = _sample_variants(primer_str, max_samples=64)

    thermo_kwargs = {"mv_conc": 50.0, "dv_conc": 1.5, "dntp_conc": 0.2, "dna_conc": 250.0}
    tms, homodimers, hairpins = [], [], []
    for var in variants:
        tms.append(primer3.calc_tm(var, **thermo_kwargs))
        homodimers.append(primer3.calc_homodimer(var, **thermo_kwargs).dg)
        hairpins.append(primer3.calc_hairpin(var, **thermo_kwargs).dg)

    mean_tm = float(np.mean(tms))
    if not (45.0 <= mean_tm <= 70.0):
        return None
    if (max(tms) - min(tms)) > 9.0:
        return None
    if min(homodimers) < -10500 or min(hairpins) < -10500:
        return None

    bind_mask = _compute_binding_mask(
        clean_matrix, primer_str, is_reverse=is_reverse, max_mm=max_mm, clamp_len=clamp_len
    )
    spanning_rows = np.sum(clean_matrix != "-", axis=1) >= (p_len // 2)
    if np.sum(spanning_rows) < 15:
        return None
    site_cov = float(np.mean(bind_mask[spanning_rows]))
    if site_cov < 0.45:
        return None

    return {
        "seq": primer_str,
        "length": p_len,
        "degeneracy": degeneracy,
        "mean_tm": round(mean_tm, 1),
        "site_cov": site_cov,
        "bind_mask": bind_mask,
        "span_mask": spanning_rows,
        "variants": variants,
    }


def _score_single_anchor(cand: dict, preferred_len: int = 21) -> float:
    cov_score = cand["site_cov"] * 100.0
    len_bonus = 0.25 * min(cand["length"], preferred_len)
    tm_dist = max(0.0, 55.0 - cand["mean_tm"]) + max(0.0, cand["mean_tm"] - 66.0)
    deg_penalty = 0.60 * np.log2(max(1, cand["degeneracy"]))
    return cov_score + len_bonus - (0.4 * tm_dist) - deg_penalty


def _entropy_ok_3prime_weighted(
    entropies_slice: np.ndarray, max_entropy: float, is_reverse: bool, core_len: int = 10
) -> bool:
    p_len = len(entropies_slice)
    if p_len <= core_len:
        return float(np.mean(entropies_slice)) <= max_entropy

    if is_reverse:
        core_ent = entropies_slice[:core_len]
        tail_ent = entropies_slice[core_len:]
    else:
        core_ent = entropies_slice[-core_len:]
        tail_ent = entropies_slice[:-core_len]

    return (
        float(np.mean(core_ent)) <= max_entropy
        and float(np.mean(tail_ent)) <= (max_entropy * 1.45)
    )


def _deduplicate_anchors_by_3prime(anchors: list[dict], is_reverse: bool, bin_size: int = 5) -> list[dict]:
    best_by_bin: dict[int, tuple[float, dict]] = {}
    for anc in anchors:
        three_prime_coord = anc["start"] if is_reverse else anc["end"]
        locus_bin = three_prime_coord // bin_size
        sc = _score_single_anchor(anc)
        if locus_bin not in best_by_bin or sc > best_by_bin[locus_bin][0]:
            best_by_bin[locus_bin] = (sc, anc)
    return [item[1] for item in best_by_bin.values()]


def discover_conserved_anchors(
    aligned_fasta: Path,
    eval_rank: str,
    min_amp: int,
    max_amp: int,
    user_max_deg: int = None,
    max_mm: int = 3,
    min_primer_len: int = 18,
    max_primer_len: int = 28,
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
    auto_cap = 1024 if n_unique_taxa > 5000 else (512 if n_unique_taxa > 300 else 128)
    base_max_deg = user_max_deg if user_max_deg is not None else auto_cap

    valid_cols = entropies[gap_fracs <= 0.35]
    bg_entropy = float(np.median(valid_cols)) if len(valid_cols) > 0 else 0.8
    ent_floor = max(1.25, round(bg_entropy * 1.05, 2))

    tier2_deg = user_max_deg if user_max_deg is not None else max(base_max_deg, 512)
    tier3_deg = user_max_deg if user_max_deg is not None else max(base_max_deg, 1024)
    calibration_tiers = [
        {"min_freq": 0.12, "max_deg": base_max_deg, "max_entropy": ent_floor},
        {"min_freq": 0.08, "max_deg": tier2_deg, "max_entropy": ent_floor + 0.25},
        {"min_freq": 0.05, "max_deg": tier3_deg, "max_entropy": ent_floor + 0.45},
    ]

    primer_lengths = [L for L in range(min_primer_len, max_primer_len + 1)]
    valid_pairs = []
    seen_global = set()

    for tier_idx, tier in enumerate(calibration_tiers):
        raw_fwd, raw_rev = [], []

        for start in range(0, aln_len - min_primer_len):
            if (
                np.median(gap_fracs[start : start + min_primer_len]) > 0.35
                or np.percentile(gap_fracs[start : start + min_primer_len], 80) > 0.45
            ):
                continue

            for p_len in primer_lengths:
                end = start + p_len
                if end > aln_len or np.percentile(gap_fracs[start:end], 80) > 0.45:
                    continue

                ent_slice = entropies[start:end]

                if _entropy_ok_3prime_weighted(ent_slice, tier["max_entropy"], is_reverse=False):
                    f_cand = try_design_primer_at_slice(
                        aln_matrix[:, start:end],
                        is_reverse=False,
                        min_freq=tier["min_freq"],
                        max_degeneracy=tier["max_deg"],
                        max_mm=max_mm,
                        clamp_len=1,
                    )
                    if f_cand:
                        raw_fwd.append({**f_cand, "start": start, "end": end})

                if _entropy_ok_3prime_weighted(ent_slice, tier["max_entropy"], is_reverse=True):
                    r_cand = try_design_primer_at_slice(
                        aln_matrix[:, start:end],
                        is_reverse=True,
                        min_freq=tier["min_freq"],
                        max_degeneracy=tier["max_deg"],
                        max_mm=max_mm,
                        clamp_len=1,
                    )
                    if r_cand:
                        raw_rev.append({**r_cand, "start": start, "end": end})

        fwd_anchors = _deduplicate_anchors_by_3prime(raw_fwd, is_reverse=False, bin_size=5)
        rev_anchors = _deduplicate_anchors_by_3prime(raw_rev, is_reverse=True, bin_size=5)

        tier_pairs = []
        for f in fwd_anchors:
            for r in rev_anchors:
                if r["start"] <= f["end"] + 15:
                    continue
                msa_span = r["end"] - f["start"]
                if msa_span < min_amp * 0.8 or msa_span > max_amp * 2.5:
                    continue
                if abs(f["mean_tm"] - r["mean_tm"]) > 8.0:
                    continue

                both_span = f["span_mask"] & r["span_mask"]
                if np.sum(both_span) < 10:
                    continue
                joint_bind = f["bind_mask"] & r["bind_mask"]
                est_cov = float(np.mean(joint_bind[both_span]))
                if est_cov < 0.35:
                    continue

                slice_block = aln_matrix[joint_bind, f["start"] : r["end"]]
                if slice_block.shape[0] == 0:
                    continue
                ungapped_lens = np.sum(slice_block != "-", axis=1)
                med_amp_len = float(np.median(ungapped_lens))
                if not (min_amp <= med_amp_len <= max_amp):
                    continue

                core_slice = aln_matrix[:, f["end"] : r["start"]]
                taxid_to_haps = defaultdict(set)
                all_haps = set()
                for row_idx in np.where(joint_bind)[0]:
                    hap = "".join(core_slice[row_idx]).replace("-", "")
                    if len(hap) >= 15:
                        taxid_to_haps[taxids[row_idx]].add(hap)
                        all_haps.add(hap)

                res_ratio = len(all_haps) / max(1, len(taxid_to_haps))
                deg_penalty = 0.02 * np.log2(max(1, f["degeneracy"] * r["degeneracy"]))
                pair_score = (2.0 * est_cov) + (2.5 * res_ratio) - deg_penalty

                coord_key = (f["seq"], r["seq"])
                f_clean = {k: v for k, v in f.items() if k not in ("bind_mask", "span_mask")}
                r_clean = {k: v for k, v in r.items() if k not in ("bind_mask", "span_mask")}
                pair_obj = {
                    "score": pair_score,
                    "est_cov": round(est_cov * 100.0, 1),
                    "fwd": f_clean,
                    "rev": r_clean,
                    "med_amp_len": med_amp_len,
                }
                tier_pairs.append(pair_obj)
                if coord_key not in seen_global:
                    seen_global.add(coord_key)
                    valid_pairs.append(pair_obj)

        valid_pairs.sort(key=lambda x: x["score"], reverse=True)
        tier_pairs.sort(key=lambda x: x["score"], reverse=True)

        top_cov = valid_pairs[0]["est_cov"] if valid_pairs else 0.0
        if len(valid_pairs) >= 15 and top_cov >= 75.0:
            print(
                f"      Auto-calibrated at Tier {tier_idx + 1} "
                f"(min_freq={tier['min_freq']}, max_deg={tier['max_deg']}): "
                f"found {len(valid_pairs)} distinct locus pairs (top alignment coverage: {top_cov}%)."
            )
            break
        elif tier_idx < len(calibration_tiers) - 1:
            print(
                f"      Tier {tier_idx + 1} yielded {len(tier_pairs)} pairs "
                f"(cumulative: {len(valid_pairs)}, top alignment coverage: {top_cov}%). Escalating to Tier {tier_idx + 2}..."
            )
        else:
            print(
                f"      Completed Tier {tier_idx + 1} (max sensitivity): "
                f"found {len(valid_pairs)} distinct locus pairs (top alignment coverage: {top_cov}%)."
            )

    return valid_pairs
