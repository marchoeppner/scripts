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

# Global caches inherited copy-on-write by forked workers on Linux/macOS
_SEQ_BIT_CACHE: dict[str, np.ndarray] = {}
_FWD_HIT_CACHE: dict[tuple, list[tuple]] = {}


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def encode_iupac_bits(seq: str) -> np.ndarray:
    """Convert an ASCII DNA/IUPAC string into a uint8 array of 4-bit nucleotide masks."""
    raw = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    return _ASCII_TO_BIT[np.minimum(raw, 127)]


def prewarm_seq_cache(all_records: list) -> None:
    """Pre-encode all FASTA sequences once in the main process before spawning workers."""
    for acc, _, _, seq in all_records:
        if acc not in _SEQ_BIT_CACHE:
            _SEQ_BIT_CACHE[acc] = encode_iupac_bits(seq)


def build_clamp_regex(iupac_seq: str, clamp_len: int = 1, is_reverse: bool = False) -> re.Pattern:
    """Compile a fast C-level regex matching ONLY the biological 3' clamp bases."""
    clamp_part = iupac_seq[:clamp_len] if is_reverse else iupac_seq[-clamp_len:]
    clamp_regex = "".join(
        f"[{''.join(sorted(IUPAC_REV[ch]))}]" if len(IUPAC_REV[ch]) > 1 else ch
        for ch in clamp_part
    )
    return re.compile(clamp_regex)


def match_primer_fast(
    clamp_regex: re.Pattern,
    body_bits: np.ndarray,
    seq: str,
    seq_bits: np.ndarray,
    p_len: int,
    max_mm: int = 3,
    clamp_len: int = 1,
    is_reverse: bool = False,
    search_start: int = 0,
    search_end: int = None,
) -> int:
    """
    Jump directly to biological 3'-clamp hits via C-regex, then check ALL IUPAC
    degenerate variants simultaneously via a single bitwise AND across the 5' body.
    """
    seq_len = len(seq_bits)
    if search_end is None or search_end > seq_len:
        search_end = seq_len
    body_len = p_len - clamp_len

    if is_reverse:
        clamp_scan_start = max(0, search_start)
        clamp_scan_end = min(search_end, seq_len - body_len)
        if clamp_scan_start >= clamp_scan_end:
            return -1
        for m in clamp_regex.finditer(seq, clamp_scan_start, clamp_scan_end):
            pos = m.start()
            win_bits = seq_bits[pos + clamp_len : pos + p_len]
            if len(win_bits) == body_len and int(np.count_nonzero((win_bits & body_bits) == 0)) <= max_mm:
                return pos
    else:
        clamp_scan_start = max(0, search_start) + body_len
        if clamp_scan_start >= search_end:
            return -1
        for m in clamp_regex.finditer(seq, clamp_scan_start, search_end):
            pos = m.start() - body_len
            if pos < 0 or pos + body_len > seq_len:
                continue
            win_bits = seq_bits[pos : pos + body_len]
            if int(np.count_nonzero((win_bits & body_bits) == 0)) <= max_mm:
                return pos
    return -1


def _get_forward_hits(
    fwd_seq: str, all_records: list, min_amp: int, max_mm: int, clamp_len: int, cache_tag: str = "target"
) -> list[tuple]:
    """Compute and cache forward primer binding positions across all_records once per unique fwd_seq."""
    cache_key = (cache_tag, fwd_seq, min_amp, max_mm, clamp_len)

    if cache_key in _FWD_HIT_CACHE:
        return _FWD_HIT_CACHE[cache_key]

    f_len = len(fwd_seq)
    f_regex = build_clamp_regex(fwd_seq, clamp_len=clamp_len, is_reverse=False)
    f_body_bits = encode_iupac_bits(fwd_seq[:-clamp_len])

    hits = []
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
            f_regex, f_body_bits, seq, seq_bits, f_len,
            max_mm=max_mm, clamp_len=clamp_len, is_reverse=False,
            search_start=0, search_end=f_search_end
        )
        if f_pos != -1:
            hits.append((acc, eval_taxid, rank_taxids, seq, seq_bits, f_pos))

    _FWD_HIT_CACHE[cache_key] = hits
    return hits


def evaluate_primer_pair(
    fwd: dict,
    rev: dict,
    all_records: list,
    eval_rank: str,
    min_amp: int,
    max_amp: int,
    max_mm: int = 3,
    clamp_len: int = 2,
    offtarget_records: list = None,
):
    thermo_kwargs = {"mv_conc": 50.0, "dv_conc": 1.5, "dntp_conc": 0.2, "dna_conc": 250.0}
    fwd_rep = next(iter(fwd["variants"]))
    rev_rep = next(iter(rev["variants"]))
    if primer3.calc_heterodimer(fwd_rep, rev_rep, **thermo_kwargs).dg < -10000:
        return None

    rev_rc_seq = revcomp(rev["seq"])
    f_len = len(fwd["seq"])
    r_len = len(rev["seq"])

    r_regex = build_clamp_regex(rev_rc_seq, clamp_len=clamp_len, is_reverse=True)
    r_body_bits = encode_iupac_bits(rev_rc_seq[clamp_len:])

    all_taxids = {eval_tid for _, eval_tid, _, _ in all_records}
    span_eligible_taxids = {eval_tid for _, eval_tid, _, seq in all_records if len(seq) >= min_amp}

    amplified_taxids = set()
    amp_lengths = []

    rank_to_insert_map = {rk: defaultdict(set) for rk in ["species", "genus", "family"]}
    rank_to_amp_taxa = {rk: set() for rk in ["species", "genus", "family"]}

    fwd_hits = _get_forward_hits(fwd["seq"], all_records, min_amp, max_mm, clamp_len)

    for acc, eval_taxid, rank_taxids, seq, seq_bits, f_pos in fwd_hits:
        seq_len = len(seq)
        r_search_start = f_pos + min_amp - r_len
        r_search_end = min(seq_len, f_pos + max_amp)
        if r_search_start >= r_search_end:
            continue

        r_pos = match_primer_fast(
            r_regex, r_body_bits, seq, seq_bits, r_len,
            max_mm=max_mm, clamp_len=clamp_len, is_reverse=True,
            search_start=r_search_start, search_end=r_search_end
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

    offtarget_cov_pct = 0.0
    if offtarget_records:
        off_all_taxids = {eval_tid for _, eval_tid, _, _ in offtarget_records}
        off_amp_taxids = set()
        off_fwd_hits = _get_forward_hits(fwd["seq"], offtarget_records, min_amp, max_mm, clamp_len, cache_tag="offtarget")
        for acc, eval_taxid, _, seq, seq_bits, f_pos in off_fwd_hits:
            r_search_start = f_pos + min_amp - r_len
            r_search_end = min(len(seq), f_pos + max_amp)
            if r_search_start >= r_search_end:
                continue
            if match_primer_fast(
                r_regex, r_body_bits, seq, seq_bits, r_len,
                max_mm=max_mm, clamp_len=clamp_len, is_reverse=True,
                search_start=r_search_start, search_end=r_search_end
            ) != -1:
                off_amp_taxids.add(eval_taxid)
        if off_all_taxids:
            offtarget_cov_pct = round(100.0 * len(off_amp_taxids) / len(off_all_taxids), 1)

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
        "offtarget_cov_pct": offtarget_cov_pct
    }
