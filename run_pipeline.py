#!/usr/bin/env python3
"""
Run the full GSE67520 boundary-movement pipeline from raw GEO files to the
display item (Fig 1), in order:

  1. download peak BEDs from GEO           -> data/raw/GSE67520/
  2. merge peaks into 25-kb domains        -> data/processed/domains/
  3. reciprocal nearest-edge matching      -> results/tables/step03_*.tsv
  4. summary statistics + Fig 1            -> results/figures/Fig1_*.png/.pdf
  5. parameter sensitivity (Fig S1)        -> results/figures/FigS1_*.png
  6. Chen RNA GSE67462 -> successive DEGs  -> results/tables/step06_*.tsv
  7. promoter H3K27me3 gain/loss vs
     expression change (Fig 1B, Fig 1A+B)   -> results/figures/Fig1B_*, Fig1_combined.*
  8. concordant genes + GO BP (Fig 2)      -> results/figures/Fig2_*.png/.pdf

Usage (from the repository root):
    python run_pipeline.py              # all steps
    python run_pipeline.py --skip-sensitivity
"""

import argparse
import time

from pipeline import config
from pipeline.step01_download import download_all
from pipeline.step02_domains import build_all_domains
from pipeline.step03_boundaries import track_all
from pipeline.step04_summarize_plot import summarise, compare_to_writeup, plot_expansion_fraction
from pipeline.step05_sensitivity import run_sensitivity, plot_sensitivity
from pipeline.step06_expression import run_expression
from pipeline.step07_promoter_k27_expression import run_step7
from pipeline.step08_genes_GO import run_step8


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--skip-sensitivity", action="store_true",
                    help="skip step 5 (parameter grid)")
    args = ap.parse_args()
    t0 = time.time()

    print("[1/8] Downloading GSE67520 peak files")
    download_all()

    print(f"[2/8] Merging peaks into domains (gap <= {config.MERGE_DISTANCE_BP:,} bp)")
    domains = build_all_domains()

    print("[3/8] Matching boundaries between adjacent time points")
    movement = track_all(domains)

    print("[4/8] Summarising and plotting Fig 1")
    summary = summarise(movement)
    cols = ["mark", "transition", "n_matched", "n_stationary", "n_expansion",
            "n_contraction", "expansion_fraction", "q_BH"]
    print(summary[cols].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print("\nRecomputed vs draft write-up (%):")
    print(compare_to_writeup(summary).to_string(index=False))
    plot_expansion_fraction(summary)

    if not args.skip_sensitivity:
        print("[5/8] Sensitivity analysis (Fig S1)")
        plot_sensitivity(run_sensitivity())

    print("[6/8] Chen RNA (GSE67462): differential expression between successive days")
    expr, de = run_expression()

    print("[7/8] Promoter H3K27me3 gain/loss vs expression change (Fig 1B)")
    classes, tests, build = run_step7(domains, de, summary_fig1a=summary)

    print("[8/8] Concordant genes and GO Biological Process enrichment (Fig 2)")
    run_step8(classes, expr)

    print(f"\nDone in {time.time() - t0:.0f} s. Figures: {config.FIG_DIR}  Tables: {config.TABLE_DIR}")


if __name__ == "__main__":
    main()
