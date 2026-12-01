import re
from collections import defaultdict

import numpy as np
import primer3

from anchor_designer import COMPLEMENT, IUPAC_REV


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def build_primer_regex(iupac_seq: str, max_mm: int = 3, clamp_len: int = 2) -> re.Pattern:
    """
    Compiles an IUPAC degenerate primer into a C-level regex pattern:
    - Exact IUPAC character class match on the 3' clamp (`clamp_len` bases)
    - Fast regex scan for candidate windows, followed by exact mismatch count
    """
    clamp_part = iupac_seq[-clamp_len:]
    clamp_regex = "".join(
        f"[{''.join(sorted(IUPAC_REV[ch]))}]" if len(IUPAC_REV[ch]) > 1 else ch
        for ch in clamp_part
    )
    prefix_len = len(iupac_seq) - clamp_len
    # Match any `prefix_len` bases followed immediately by an exact 3'-clamp match
    return re.compile(f"(?=([ACGT]{{{prefix_len}}}{clamp_regex}))")


def compile_variant_masks(variants: list, clamp_len: int = 2) -> list:
    """Pre-encodes primer prefixes as NumPy uint8 byte arrays for vectorized mismatch counting."""
    return [np.frombuffer(v[:-clamp_len].encode("ascii"), dtype=np.uint8) for v in variants]


def match_primer_fast(
    clamp_regex: re.Pattern,
    variant_masks: list,
    seq: str,
    seq_bytes: np.ndarray,
    p_len: int,
    max_mm: int = 3,
    clamp_len: int = 2,
    search_start: int = 0,
    search_end: int = None,
) -> int:
    """Uses C-regex to jump straight to 3'-clamp hits, then checks mismatches via NumPy."""
    if search_end is None:
        search_end = len(seq)
    prefix_len = p_len - clamp_len

    for m in clamp_regex.finditer(seq, search_start, search_end):
        pos = m.start()
        if pos + p_len > search_end:
            break
        win_bytes = seq_bytes[pos : pos + prefix_len]
        for v_mask in variant_masks:
            if int(np.count_nonzero(win_bytes != v_mask)) <= max_mm:
                return pos
    return -1


def evaluate_primer_pair(
    fwd: dict,
    rev: dict,
    all_records: list,
    eval_rank: str,
    min_amp: int,
    max_amp: int,
    max_mm: int = 3,
):
    thermo_kwargs = {"mv_conc": 50.0, "dv_conc": 1.5, "dntp_conc": 0.2, "dna_conc": 250.0}
    fwd_rep = next(iter(fwd["variants"]))
    rev_rep = next(iter(rev["variants"]))
    if primer3.calc_heterodimer(fwd_rep, rev_rep, **thermo_kwargs).dg < -10000:
        return None

    rev_rc_seq = revcomp(rev["seq"])
    rev_rc_variants = [revcomp(v) for v in rev["variants"]]

    f_len = len(fwd["seq"])
    r_len = len(rev["seq"])
    clamp_len = 2

    # Precompile C-regexes and uint8 byte masks once per primer pair
    f_regex = build_primer_regex(fwd["seq"], max_mm=max_mm, clamp_len=clamp_len)
    r_regex = build_primer_regex(rev_rc_seq, max_mm=max_mm, clamp_len=clamp_len)
    f_masks = compile_variant_masks(fwd["variants"], clamp_len=clamp_len)
    r_masks = compile_variant_masks(rev_rc_variants, clamp_len=clamp_len)

    all_taxids = {eval_tid for _, eval_tid, _, _ in all_records}
    span_eligible_taxids = {eval_tid for _, eval_tid, _, seq in all_records if len(seq) >= min_amp}

    amplified_taxids = set()
    amp_lengths = list()

    rank_to_insert_map = {rk: defaultdict(set) for rk in ["species", "genus", "family"]}
    rank_to_amp_taxa = {rk: set() for rk in ["species", "genus", "family"]}

    for acc, eval_taxid, rank_taxids, seq in all_records:
        seq_len = len(seq)
        if seq_len < min_amp:
            continue

        seq_bytes = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)

        # Forward primer can only land early enough to fit min_amp
        f_search_end = seq_len - min_amp + f_len
        f_pos = match_primer_fast(
            f_regex, f_masks, seq, seq_bytes, f_len,
            max_mm=max_mm, clamp_len=clamp_len, search_start=0, search_end=f_search_end
        )
        if f_pos == -1:
            continue

        # Reverse primer can ONLY land inside [f_pos + min_amp - r_len, f_pos + max_amp]
        r_search_start = f_pos + min_amp - r_len
        r_search_end = min(seq_len, f_pos + max_amp)
        if r_search_start >= r_search_end:
            continue

        r_pos = match_primer_fast(
            r_regex, r_masks, seq, seq_bytes, r_len,
            max_mm=max_mm, clamp_len=clamp_len, search_start=r_search_start, search_end=r_search_end
        )
        if r_pos == -1:
            continue

        total_amp_len = (r_pos + r_len) - f_pos
        insert_seq = seq[f_pos + f_len : r_pos]
        amplified_taxids.add(eval_taxid)
        amp_lengths.append(total_amp_len)

        for rk in ["species", "genus", "family"]:
            if rk in rank_taxids:
                rk_tid = rank_taxids[rk]
                rank_to_amp_taxa[rk].add(rk_tid)
                rank_to_insert_map[rk][insert_seq].add(rk_tid)

    if not amplified_taxids:
        return None

    res_pcts = {}
    for rk in ["species", "genus", "family"]:
        total_rk = len({rk_map[rk] for _, _, rk_map, _ in all_records if rk in rk_map})
        if total_rk == 0:
            res_pcts[rk] = 0.0
            continue
        ambiguous = set()
        for tset in rank_to_insert_map[rk].values():
            if len(tset) > 1:
                ambiguous.update(tset)
        resolved = rank_to_amp_taxa[rk] - ambiguous
        res_pcts[rk] = round(100.0 * len(resolved) / total_rk, 1)

    sp_ambiguous = set()
    for tset in rank_to_insert_map["species"].values():
        if len(tset) > 1:
            sp_ambiguous.update(tset)
    sp_resolved = rank_to_amp_taxa["species"] - sp_ambiguous

    return {
        "fwd_seq": fwd["seq"],
        "rev_seq": rev["seq"],
        "fwd_deg": fwd["degeneracy"],
        "rev_deg": rev["degeneracy"],
        "fwd_tm": fwd["mean_tm"],
        "rev_tm": rev["mean_tm"],
        "mean_amp_len": round(float(np.mean(amp_lengths)), 1),
        "all_cov_pct": round(100.0 * len(amplified_taxids) / len(all_taxids), 1),
        "span_cov_pct": round(100.0 * len(amplified_taxids) / max(1, len(span_eligible_taxids)), 1),
        "sp_res_pct": res_pcts["species"],
        "gen_res_pct": res_pcts["genus"],
        "fam_res_pct": res_pcts["family"],
        "amplified_taxids": amplified_taxids,
        "resolved_sp_taxids": sp_resolved,
        "total_taxids": len(all_taxids),
    }
