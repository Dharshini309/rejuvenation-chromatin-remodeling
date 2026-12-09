"""
Step 2 - Turn peak calls into chromatin domains.

Broad histone marks such as H3K27me3 are called as many short, fragmented
peaks. Neighbouring peaks separated by small gaps usually belong to one
continuous repressive domain, so we merge peaks whose gap is
<= config.MERGE_DISTANCE_BP (25 kb). This is exactly what
`bedtools merge -d 25000` does; we implement it in pandas so the pipeline
has no command-line dependencies.

Outputs (per mark and day):
  data/processed/domains/<mark>_<day>_domains_<N>kb.bed
  results/tables/step02_domain_summary.tsv   (count, size, genome coverage)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import config


def read_peaks(path: Path, keep_chroms=config.KEEP_CHROMS) -> pd.DataFrame:
    """Read the first three BED columns (chrom, 0-based start, end)."""
    peaks = pd.read_csv(path, sep=r"\s+", header=None, usecols=[0, 1, 2],
                        names=["chrom", "start", "end"], comment="#",
                        dtype={0: str})
    # drop UCSC 'track'/'browser' header lines if present
    peaks = peaks[~peaks["chrom"].str.startswith(("track", "browser"))]
    peaks = peaks.astype({"start": np.int64, "end": np.int64})
    # harmonise chromosome names ("1" -> "chr1") before filtering
    peaks["chrom"] = np.where(peaks["chrom"].str.startswith("chr"),
                              peaks["chrom"], "chr" + peaks["chrom"])
    if keep_chroms is not None:
        peaks = peaks[peaks["chrom"].isin(keep_chroms)]
    return peaks.reset_index(drop=True)


def merge_intervals(peaks: pd.DataFrame, max_gap: int) -> pd.DataFrame:
    """
    Merge overlapping intervals and intervals separated by <= max_gap bp.

    Works chromosome by chromosome on start-sorted intervals: a new domain
    starts whenever the next peak begins more than max_gap after the
    furthest end seen so far in the current domain.
    """
    out = []
    for chrom, grp in peaks.sort_values(["chrom", "start", "end"]).groupby("chrom", sort=True):
        starts = grp["start"].to_numpy()
        ends = grp["end"].to_numpy()
        running_end = np.maximum.accumulate(ends)
        # gap between this peak and the furthest-reaching earlier peak
        new_domain = np.ones(len(starts), dtype=bool)
        new_domain[1:] = starts[1:] - running_end[:-1] > max_gap
        domain_id = np.cumsum(new_domain)
        merged = (pd.DataFrame({"start": starts, "end": ends, "id": domain_id})
                  .groupby("id").agg(start=("start", "min"), end=("end", "max"),
                                     n_peaks=("start", "size")))
        merged.insert(0, "chrom", chrom)
        out.append(merged)
    cols = ["chrom", "start", "end", "n_peaks"]
    if not out:
        return pd.DataFrame(columns=cols)
    return pd.concat(out, ignore_index=True)[cols]


def build_all_domains(merge_bp: int = config.MERGE_DISTANCE_BP,
                      raw_dir: Path = config.RAW_DIR,
                      write: bool = True) -> dict:
    """Return {(mark, day): domains DataFrame}; optionally write BEDs + summary."""
    domains, summary = {}, []
    if write:
        config.DOMAIN_DIR.mkdir(parents=True, exist_ok=True)
        config.TABLE_DIR.mkdir(parents=True, exist_ok=True)
    for mark, by_day in config.SAMPLES.items():
        for day, (gsm, fname) in by_day.items():
            peaks = read_peaks(raw_dir / fname)
            dom = merge_intervals(peaks, merge_bp)
            domains[(mark, day)] = dom
            length = dom["end"] - dom["start"]
            summary.append(dict(mark=mark, day=day, gsm=gsm, n_peaks=len(peaks),
                                n_domains=len(dom),
                                median_domain_kb=length.median() / 1e3,
                                mean_domain_kb=length.mean() / 1e3,
                                total_coverage_mb=length.sum() / 1e6))
            if write:
                out = config.DOMAIN_DIR / f"{mark}_{day}_domains_{merge_bp // 1000}kb.bed"
                dom.to_csv(out, sep="\t", header=False, index=False)
    summary = pd.DataFrame(summary)
    if write:
        summary.to_csv(config.TABLE_DIR / "step02_domain_summary.tsv", sep="\t", index=False)
    return domains


if __name__ == "__main__":
    build_all_domains()
    print(pd.read_csv(config.TABLE_DIR / "step02_domain_summary.tsv", sep="\t").to_string(index=False))
