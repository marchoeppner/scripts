#!/usr/bin/env python3
import argparse
import os
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial
from pathlib import Path

import primer3

from anchor_designer import discover_conserved_anchors
from insilico_pcr import evaluate_primer_pair
from midori_utils import RANK_ORDER, filter_and_subsample, run_mafft


def build_primer_cocktail(results: list, max_pairs: int = 3) -> list:
    """
    Greedy Set Cover: iteratively selects complementary primer pairs that maximize
    cumulative taxonomic coverage and resolution without severe cross-dimers.
    """
    if not results:
        return list()

    total_taxids = next(iter(results))["total_taxids"]
    covered_so_far = set()
    resolved_so_far = set()
    cocktail = list()
    remaining = list(results)
    thermo_kwargs = {"mv_conc": 50.0, "dv_conc": 1.5, "dntp_conc": 0.2, "dna_conc": 250.0}

    for step in range(max_pairs):
        best_candidate = None
        best_gain = -1

        for cand in remaining:
            new_cov = len(cand["amplified_taxids"] - covered_so_far)
            new_res = len(cand["resolved_sp_taxids"] - resolved_so_far)
            gain_score = (new_cov * 2) + new_res
            if gain_score <= 0:
                continue

            dimer_ok = True
            for existing in cocktail:
                for p_new in (cand["fwd_seq"], cand["rev_seq"]):
                    for p_old in (existing["fwd_seq"], existing["rev_seq"]):
                        clean_new = p_new.translate(str.maketrans("RYSWKMBDHVN", "ACAGACAAAAC"))
                        clean_old = p_old.translate(str.maketrans("RYSWKMBDHVN", "ACAGACAAAAC"))
                        if primer3.calc_heterodimer(clean_new, clean_old, **thermo_kwargs).dg < -10500:
                            dimer_ok = False
                            break
            if not dimer_ok:
                continue

            if gain_score > best_gain:
                best_gain = gain_score
                best_candidate = cand

        if best_candidate is None:
            break

        covered_so_far |= best_candidate["amplified_taxids"]
        resolved_so_far |= best_candidate["resolved_sp_taxids"]
        remaining.remove(best_candidate)

        cocktail.append({
            **best_candidate,
            "cum_cov_pct": round(100.0 * len(covered_so_far) / total_taxids, 1),
            "cum_res_pct": round(100.0 * len(resolved_so_far) / total_taxids, 1),
        })

    return cocktail


def _eval_worker(cand: dict, eval_records: list, rank: str, min_amp: int, max_amp: int, max_mm: int):
    return evaluate_primer_pair(
        cand["fwd"], cand["rev"], eval_records, rank, min_amp, max_amp, max_mm=max_mm
    )


def main():
    parser = argparse.ArgumentParser(description="Self-Calibrating Amplicon Primer Designer")
    parser.add_argument("--fasta", required=True, type=Path, help="Input MIDORI2 FASTA file")
    parser.add_argument("--clade-taxid", required=True, type=int, help="Target clade NCBI TaxID")
    parser.add_argument("--rank", default="species", choices=RANK_ORDER, help="Target rank for coverage")
    parser.add_argument("--min-amp", type=int, default=100, help="Min amplicon length (including primers)")
    parser.add_argument("--max-amp", type=int, default=250, help="Max amplicon length (including primers)")
    parser.add_argument("--max-deg", type=int, default=None, help="Optional max degeneracy override (default: auto)")
    parser.add_argument("--max-mm", type=int, default=3, help="Max mismatches allowed outside 3' clamp")
    parser.add_argument("--threads", type=int, default=-1, help="CPU threads (-1 = all)")
    args = parser.parse_args()

    workers = os.cpu_count() if args.threads == -1 else max(1, args.threads)

    with tempfile.TemporaryDirectory() as tmp:
        work_dir = Path(tmp)
        print(f"[1/4] Filtering MIDORI2 FASTA for clade TaxID {args.clade_taxid}...")
        all_records, by_taxid, centroids_fa = filter_and_subsample(
            args.fasta, args.clade_taxid, args.rank, max_seqs_per_taxid=2, work_dir=work_dir
        )
        print(f"      Found {len(all_records)} unique sequences across {len(by_taxid)} unique {args.rank} TaxIDs.")

        # Cap evaluation dataset to 1 longest sequence per TaxID when clade has >10,000 TaxIDs
        if len(by_taxid) > 10000:
            eval_records = [
                max(entries, key=lambda x: len(x[-1]))
                for entries in by_taxid.values()
            ]
            print(f"      Large clade detected: benchmarking in silico PCR across {len(eval_records)} representative TaxID sequences.")
        else:
            eval_records = all_records

        print("[2/4] Aligning representative centroids with MAFFT...")
        aligned_fa = run_mafft(centroids_fa, work_dir, threads=args.threads)

        print("[3/4] Auto-calibrating conserved primer anchors and pairing across layout...")
        candidate_pairs = discover_conserved_anchors(
            aligned_fa, args.rank, args.min_amp, args.max_amp, user_max_deg=args.max_deg
        )

        print(f"[4/4] Running parallel in silico PCR on {len(candidate_pairs)} primer regions ({workers} workers)...")
        results = list()
        worker_fn = partial(
            _eval_worker,
            eval_records=eval_records,
            rank=args.rank,
            min_amp=args.min_amp,
            max_amp=args.max_amp,
            max_mm=args.max_mm,
        )

        with ProcessPoolExecutor(max_workers=workers) as executor:
            futures = [executor.submit(worker_fn, cand) for cand in candidate_pairs]
            for done_idx, fut in enumerate(as_completed(futures), 1):
                eval_res = fut.result()
                if eval_res:
                    results.append(eval_res)
                if done_idx % 5 == 0 or done_idx == len(candidate_pairs):
                    print(f"      Completed {done_idx}/{len(candidate_pairs)} candidate regions...")

        results.sort(key=lambda x: (x["span_cov_pct"], x["gen_res_pct"], x["sp_res_pct"]), reverse=True)

        print(f"\nTop Validated Primer Pairs ({len(results)} valid):\n")
        header = (
            f"{'Rank':<5} {'Forward (5->3)':<25} {'Reverse (5->3)':<25} "
            f"{'Deg(F/R)':<9} {'Tm(F/R)':<11} {'Len':<6} {'AllCov%':<8} {'SpanCov%':<9} {'SpRes%':<7} {'GenRes%':<8} {'FamRes%':<8}"
        )
        print(header)
        print("-" * len(header))
        for idx, r in enumerate(results[:15], 1):
            deg_str = f"{r['fwd_deg']}/{r['rev_deg']}"
            tm_str = f"{r['fwd_tm']}/{r['rev_tm']}"
            print(
                f"{idx:<5} {r['fwd_seq']:<25} {r['rev_seq']:<25} {deg_str:<9} {tm_str:<11} "
                f"{r['mean_amp_len']:<6} {r['all_cov_pct']:<8} {r['span_cov_pct']:<9} "
                f"{r['sp_res_pct']:<7} {r['gen_res_pct']:<8} {r['fam_res_pct']:<8}"
            )

        cocktail = build_primer_cocktail(results, max_pairs=3)
        if len(cocktail) > 1:
            print("\nOptimal Multiplex / Set-Cover Primer Cocktail (up to 3 pairs):\n")
            c_header = (
                f"{'Step':<6} {'Forward (5->3)':<25} {'Reverse (5->3)':<25} "
                f"{'Len':<6} {'PairCov%':<9} {'CumCov%':<9} {'CumSpRes%':<10}"
            )
            print(c_header)
            print("-" * len(c_header))
            for idx, c in enumerate(cocktail, 1):
                print(
                    f"{idx:<6} {c['fwd_seq']:<25} {c['rev_seq']:<25} "
                    f"{c['mean_amp_len']:<6} {c['all_cov_pct']:<9} "
                    f"{c['cum_cov_pct']:<9} {c['cum_res_pct']:<10}"
                )


if __name__ == "__main__":
    main()

