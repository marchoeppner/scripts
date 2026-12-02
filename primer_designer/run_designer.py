#!/usr/bin/env python3
import argparse
import os
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial
from pathlib import Path
import math
import primer3
from anchor_designer import discover_conserved_anchors
from insilico_pcr import evaluate_primer_pair, prewarm_seq_cache
from midori_utils import RANK_ORDER, filter_and_subsample, run_mafft


_WORKER_EVAL_RECORDS = []


def _rank_score(x: dict) -> float:
            # Equal priority on species coverage (AllCov%) and species resolution (SpRes%),
            # with a slight penalty for high combinatorial primer degeneracy
            deg_penalty = 0.5 * math.log2(max(1, x["fwd_deg"] * x["rev_deg"]))
            return (1.2 * x["all_cov_pct"]) + (1.0 * x["sp_res_pct"]) + (0.2 * x["gen_res_pct"]) - deg_penalty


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


def write_outputs(
    results: list,
    cocktail: list,
    out_prefix: Path,
    min_amp: int,
    max_amp: int,
    top_n: int = 25,
) -> None:
    """Export validated primer pairs, cocktail, and BarBeQuE samplesheet to TSV and FASTA."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    pairs_tsv = Path(f"{out_prefix}_pairs.tsv")
    primers_fa = Path(f"{out_prefix}_primers.fasta")
    cocktail_tsv = Path(f"{out_prefix}_cocktail.tsv")
    barbeque_tsv = Path(f"{out_prefix}_barbeque.tsv")

    tsv_cols = [
        "rank", "pair_id", "fwd_seq", "rev_seq", "fwd_len", "rev_len",
        "fwd_deg", "rev_deg", "fwd_tm", "rev_tm", "mean_amp_len",
        "all_cov_pct", "span_cov_pct", "sp_res_pct", "gen_res_pct", "fam_res_pct",
    ]
    with pairs_tsv.open("w") as fh:
        fh.write("\t".join(tsv_cols) + "\n")
        for idx, r in enumerate(results, 1):
            pair_id = f"pair_{idx:03d}"
            row = [
                str(idx), pair_id, r["fwd_seq"], r["rev_seq"],
                str(len(r["fwd_seq"])), str(len(r["rev_seq"])),
                str(r["fwd_deg"]), str(r["rev_deg"]),
                str(r["fwd_tm"]), str(r["rev_tm"]), str(r["mean_amp_len"]),
                str(r["all_cov_pct"]), str(r["span_cov_pct"]),
                str(r["sp_res_pct"]), str(r["gen_res_pct"]), str(r["fam_res_pct"]),
            ]
            fh.write("\t".join(row) + "\n")

    # BarBeQuE samplesheet format: primer \t fwd \t rev \t min \t max
    # Note: min/max in BarBeQuE reflect insert length after trimming primer binding sites
    with barbeque_tsv.open("w") as fh:
        fh.write("primer\tfwd\trev\tmin\tmax\n")
        for idx, r in enumerate(results[:top_n], 1):
            pair_id = f"{out_prefix.name}_pair_{idx:03d}"
            primer_bp = len(r["fwd_seq"]) + len(r["rev_seq"])
            insert_min = max(1, min_amp - primer_bp)
            insert_max = max(insert_min, max_amp - primer_bp)
            fh.write(f"{pair_id}\t{r['fwd_seq']}\t{r['rev_seq']}\t{insert_min}\t{insert_max}\n")

    with primers_fa.open("w") as fh:
        for idx, r in enumerate(results[:top_n], 1):
            pair_id = f"pair_{idx:03d}"
            fh.write(
                f">{pair_id}_F tm={r['fwd_tm']} deg={r['fwd_deg']} "
                f"span_cov={r['span_cov_pct']}% sp_res={r['sp_res_pct']}%\n"
                f"{r['fwd_seq']}\n"
            )
            fh.write(
                f">{pair_id}_R tm={r['rev_tm']} deg={r['rev_deg']} "
                f"span_cov={r['span_cov_pct']}% sp_res={r['sp_res_pct']}%\n"
                f"{r['rev_seq']}\n"
            )

    if cocktail:
        c_cols = [
            "step", "pair_id", "fwd_seq", "rev_seq", "mean_amp_len",
            "pair_cov_pct", "cum_cov_pct", "cum_sp_res_pct",
        ]
        with cocktail_tsv.open("w") as fh:
            fh.write("\t".join(c_cols) + "\n")
            for idx, c in enumerate(cocktail, 1):
                row = [
                    str(idx), f"cocktail_{idx:02d}", c["fwd_seq"], c["rev_seq"],
                    str(c["mean_amp_len"]), str(c["all_cov_pct"]),
                    str(c["cum_cov_pct"]), str(c["cum_res_pct"]),
                ]
                fh.write("\t".join(row) + "\n")

    print(f"\nSaved outputs:")
    print(f"  - Ranked TSV table    : {pairs_tsv} ({len(results)} pairs)")
    print(f"  - BarBeQuE samplesheet: {barbeque_tsv} (top {min(top_n, len(results))} pairs)")
    print(f"  - Top primers FASTA   : {primers_fa} (top {min(top_n, len(results))} pairs)")
    if cocktail:
        print(f"  - Cocktail TSV        : {cocktail_tsv}")


def _init_worker(eval_records: list) -> None:
    global _WORKER_EVAL_RECORDS
    _WORKER_EVAL_RECORDS = eval_records


def _eval_worker(cand: dict, rank: str, min_amp: int, max_amp: int, max_mm: int):
    return evaluate_primer_pair(
        cand["fwd"], cand["rev"], _WORKER_EVAL_RECORDS, rank, min_amp, max_amp, max_mm=max_mm
    )


def main():
    parser = argparse.ArgumentParser(description="Self-Calibrating Amplicon Primer Designer")
    parser.add_argument("--fasta", required=True, type=Path, help="Input MIDORI2 FASTA file")
    parser.add_argument("--clade-taxid", required=True, type=int, help="Target clade NCBI TaxID")
    parser.add_argument("--rank", default="species", choices=RANK_ORDER, help="Target rank for coverage")
    parser.add_argument("--min-amp", type=int, default=100, help="Min amplicon length (including primers)")
    parser.add_argument("--max-amp", type=int, default=250, help="Max amplicon length (including primers)")
    parser.add_argument("--min-primer-len", type=int, default=18, help="Min primer length in bp (default: 18)")
    parser.add_argument("--max-primer-len", type=int, default=28, help="Max primer length in bp (default: 28)")
    parser.add_argument("--max-deg", type=int, default=None, help="Optional max degeneracy override (default: auto)")
    parser.add_argument("--max-mm", type=int, default=3, help="Max mismatches allowed outside 3' clamp")
    parser.add_argument("--out-prefix", type=Path, default=Path("primer_results"), help="Output file prefix for TSV/FASTA")
    parser.add_argument("--top-n", type=int, default=25, help="Number of top pairs to write to FASTA (default: 25)")
    parser.add_argument("--threads", type=int, default=-1, help="CPU threads (-1 = all)")
    args = parser.parse_args()

    if args.min_primer_len > args.max_primer_len:
        parser.error("--min-primer-len cannot be greater than --max-primer-len")

    workers = os.cpu_count() if args.threads == -1 else max(1, args.threads)

    with tempfile.TemporaryDirectory() as tmp:
        work_dir = Path(tmp)
        print(f"[1/4] Filtering MIDORI2 FASTA for clade TaxID {args.clade_taxid}...")
        all_records, by_taxid, centroids_fa = filter_and_subsample(
            args.fasta, args.clade_taxid, args.rank, max_seqs_per_taxid=2, work_dir=work_dir
        )
        print(f"      Found {len(all_records)} unique sequences across {len(by_taxid)} unique {args.rank} TaxIDs.")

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

        print(
            f"[3/4] Auto-calibrating conserved primer anchors "
            f"({args.min_primer_len}-{args.max_primer_len} bp) and pairing across layout..."
        )
        candidate_pairs = discover_conserved_anchors(
            aligned_fa,
            args.rank,
            args.min_amp,
            args.max_amp,
            user_max_deg=args.max_deg,
            max_mm=args.max_mm,
            min_primer_len=args.min_primer_len,
            max_primer_len=args.max_primer_len,
        )

        print(f"[4/4] Running parallel in silico PCR on {len(candidate_pairs)} primer regions ({workers} workers)...")
        prewarm_seq_cache(eval_records)
        results = list()
        worker_fn = partial(
            _eval_worker,
            rank=args.rank,
            min_amp=args.min_amp,
            max_amp=args.max_amp,
            max_mm=args.max_mm,
        )

        with ProcessPoolExecutor(
            max_workers=workers,
            initializer=_init_worker,
            initargs=(eval_records,),
        ) as executor:
            for done_idx, eval_res in enumerate(executor.map(worker_fn, candidate_pairs, chunksize=25), 1):
                if eval_res:
                    results.append(eval_res)
                if done_idx % 100 == 0 or done_idx == len(candidate_pairs):
                    print(f"      Completed {done_idx}/{len(candidate_pairs)} candidate regions...")


        def _rank_score(x: dict) -> float:
            deg_penalty = 0.5 * math.log2(max(1, x["fwd_deg"] * x["rev_deg"]))
            return (1.2 * x["all_cov_pct"]) + (1.0 * x["sp_res_pct"]) + (0.2 * x["gen_res_pct"]) - deg_penalty


        results.sort(key=_rank_score, reverse=True)

        print(f"\nTop Validated Primer Pairs ({len(results)} valid):\n")
        header = (
            f"{'Rank':<5} {'Forward (5->3)':<28} {'Reverse (5->3)':<28} "
            f"{'Deg(F/R)':<9} {'Tm(F/R)':<11} {'Len':<6} {'AllCov%':<8} {'SpanCov%':<9} {'SpRes%':<7} {'GenRes%':<8} {'FamRes%':<8}"
        )
        print(header)
        print("-" * len(header))
        for idx, r in enumerate(results[:15], 1):
            deg_str = f"{r['fwd_deg']}/{r['rev_deg']}"
            tm_str = f"{r['fwd_tm']}/{r['rev_tm']}"
            print(
                f"{idx:<5} {r['fwd_seq']:<28} {r['rev_seq']:<28} {deg_str:<9} {tm_str:<11} "
                f"{r['mean_amp_len']:<6} {r['all_cov_pct']:<8} {r['span_cov_pct']:<9} "
                f"{r['sp_res_pct']:<7} {r['gen_res_pct']:<8} {r['fam_res_pct']:<8}"
            )

        cocktail = build_primer_cocktail(results, max_pairs=3)
        if len(cocktail) > 1:
            print("\nOptimal Multiplex / Set-Cover Primer Cocktail (up to 3 pairs):\n")
            c_header = (
                f"{'Step':<6} {'Forward (5->3)':<28} {'Reverse (5->3)':<28} "
                f"{'Len':<6} {'PairCov%':<9} {'CumCov%':<9} {'CumSpRes%':<10}"
            )
            print(c_header)
            print("-" * len(c_header))
            for idx, c in enumerate(cocktail, 1):
                print(
                    f"{idx:<6} {c['fwd_seq']:<28} {c['rev_seq']:<28} "
                    f"{c['mean_amp_len']:<6} {c['all_cov_pct']:<9} "
                    f"{c['cum_cov_pct']:<9} {c['cum_res_pct']:<10}"
                )

        if results:
            write_outputs(
                results,
                cocktail,
                args.out_prefix,
                min_amp=args.min_amp,
                max_amp=args.max_amp,
                top_n=args.top_n,
            )


if __name__ == "__main__":
    main()
