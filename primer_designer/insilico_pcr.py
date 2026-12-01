from collections import defaultdict

import numpy as np
import primer3

from anchor_designer import COMPLEMENT


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def match_primer_to_seq(primer_variants: list, seq: str, max_mm: int = 3, clamp_len: int = 2) -> int:
    """Finds binding position allowing up to max_mm mismatches outside the 3' clamp."""
    first_var = next(iter(primer_variants))
    p_len = len(first_var)
    seq_len = len(seq)
    for i in range(seq_len - p_len + 1):
        window = seq[i : i + p_len]
        for var in primer_variants:
            if window[-clamp_len:] != var[-clamp_len:]:
                continue
            mm = sum(1 for a, b in zip(window[:-clamp_len], var[:-clamp_len]) if a != b)
            if mm <= max_mm:
                return i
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

    rev_rc_variants = [revcomp(v) for v in rev["variants"]]
    f_len = len(fwd["seq"])
    r_len = len(rev["seq"])

    all_taxids = {eval_tid for _, eval_tid, _, _ in all_records}
    span_eligible_taxids = {eval_tid for _, eval_tid, _, seq in all_records if len(seq) >= min_amp}

    amplified_taxids = set()
    amp_lengths = []

    rank_to_insert_map = {rk: defaultdict(set) for rk in ["species", "genus", "family"]}
    rank_to_amp_taxa = {rk: set() for rk in ["species", "genus", "family"]}

    for acc, eval_taxid, rank_taxids, seq in all_records:
        if len(seq) < min_amp:
            continue
        f_pos = match_primer_to_seq(fwd["variants"], seq, max_mm=max_mm, clamp_len=2)
        if f_pos == -1:
            continue
        r_pos = match_primer_to_seq(rev_rc_variants, seq[f_pos + f_len :], max_mm=max_mm, clamp_len=2)
        if r_pos == -1:
            continue

        r_abs_start = f_pos + f_len + r_pos
        total_amp_len = (r_abs_start + r_len) - f_pos
        if not (min_amp <= total_amp_len <= max_amp):
            continue

        insert_seq = seq[f_pos + f_len : r_abs_start]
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
