import re
from collections import defaultdict

import numpy as np
import primer3

from anchor_designer import COMPLEMENT, IUPAC_REV

# ASCII lookup table mapping DNA/IUPAC characters to 4-bit masks (A=1, C=2, G=4, T=8)
_ASCII_TO_BIT = np.zeros(128, dtype=np.uint8)
for _ch, _bases in IUPAC_REV.items():
    _mask = 0
    if "A" in _bases:
        _mask |= 1
    if "C" in _bases:
        _mask |= 2
    if "G" in _bases:
        _mask |= 4
    if "T" in _bases:
        _mask |= 8
    _ASCII_TO_BIT[ord(_ch)] = _mask

# Cache encoded bit arrays keyed by FASTA accession ID (safe across GC / workers)
_SEQ_BIT_CACHE: dict[str, np.ndarray] = {}


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def encode_iupac_bits(seq: str) -> np.ndarray:
    """Convert an ASCII DNA/IUPAC string into a uint8 array of 4-bit nucleotide masks."""
    raw = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    return _ASCII_TO_BIT[np.minimum(raw, 127)]


def build_clamp_regex(iupac_seq: str, clamp_len: int = 2) -> re.Pattern:
    """Compile a fast C-level regex matching ONLY the 3' clamp bases."""
    clamp_part = iupac_seq[-clamp_len:]
    clamp_regex = "".join(
        f"[{''.join(sorted(IUPAC_REV[ch]))}]" if len(IUPAC_REV[ch]) > 1 else ch
        for ch in clamp_part
    )
    return re.compile(clamp_regex)


def match_primer_fast(
    clamp_regex: re.Pattern,
    prefix_bits: np.ndarray,
    seq: str,
    seq_bits: np.ndarray,
    p_len: int,
    max_mm: int = 3,
    clamp_len: int = 2,
    search_start: int = 0,
    search_end: int = None,
) -> int:
    """
    Jump directly to 3'-clamp hits via C-regex, then check ALL IUPAC degenerate
    variants simultaneously via a single bitwise AND across the prefix.
    """
    seq_len = len(seq_bits)
    if search_end is None or search_end > seq_len:
        search_end = seq_len
    prefix_len = p_len - clamp_len

    clamp_scan_start = max(0, search_start) + prefix_len
    if clamp_scan_start >= search_end:
        return -1

    for m in clamp_regex.finditer(seq, clamp_scan_start, search_end):
        pos = m.start() - prefix_len
        if pos < 0 or pos + prefix_len > seq_len:
            continue
        win_bits = seq_bits[pos : pos + prefix_len]
        if int(np.count_nonzero((win_bits & prefix_bits) == 0)) <= max_mm:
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
    f_len = len(fwd["seq"])
    r_len = len(rev["seq"])
    clamp_len = 2

    f_regex = build_clamp_regex(fwd["seq"], clamp_len=clamp_len)
    r_regex = build_clamp_regex(rev_rc_seq, clamp_len=clamp_len)
    f_prefix_bits = encode_iupac_bits(fwd["seq"][:-clamp_len])
    r_prefix_bits = encode_iupac_bits(rev_rc_seq[:-clamp_len])

    all_taxids = {eval_tid for _, eval_tid, _, _ in all_records}
    span_eligible_taxids = {eval_tid for _, eval_tid, _, seq in all_records if len(seq) >= min_amp}

    amplified_taxids = set()
    amp_lengths = []

    rank_to_insert_map = {rk: defaultdict(set) for rk in ["species", "genus", "family"]}
    rank_to_amp_taxa = {rk: set() for rk in ["species", "genus", "family"]}

    for acc, eval_taxid, rank_taxids, seq in all_records:
        seq_len = len(seq)
        if seq_len < min_amp:
            continue

        seq_bits = _SEQ_BIT_CACHE.get(acc)
        if seq_bits is None or len(seq_bits) != seq_len:
            seq_bits = encode_iupac_bits(seq)
            _SEQ_BIT_CACHE[acc] = seq_bits

        f_search_end = seq_len - min_amp + f_len
        f_pos = match_primer_fast(
            f_regex, f_prefix_bits, seq, seq_bits, f_len,
            max_mm=max_mm, clamp_len=clamp_len, search_start=0, search_end=f_search_end
        )
        if f_pos == -1:
            continue

        r_search_start = f_pos + min_amp - r_len
        r_search_end = min(seq_len, f_pos + max_amp)
        if r_search_start >= r_search_end:
            continue

        r_pos = match_primer_fast(
            r_regex, r_prefix_bits, seq, seq_bits, r_len,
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
