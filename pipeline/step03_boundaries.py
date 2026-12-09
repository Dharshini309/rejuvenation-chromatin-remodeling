"""
Step 3 - Track domain boundaries between adjacent time points.

Every domain has two boundaries ("edges"): a left edge (its start) and a
right edge (its end). For each adjacent pair of time points (A -> B) we:

1. Split edges by chromosome and orientation (left edges are only compared
   with left edges, right with right), because a left and a right edge mean
   opposite things.
2. Match edges by RECIPROCAL nearest neighbour: edge a (day A) and edge b
   (day B) are paired only if b is the closest same-orientation edge to a
   AND a is the closest to b. This avoids one boundary in B being claimed
   by several boundaries in A.
3. Discard pairs further apart than config.MAX_MATCH_DISTANCE_BP (250 kb);
   these are more likely different boundaries than one boundary that moved.
4. Classify displacement d = position_B - position_A:
     |d| <= 5 kb                         -> stationary
     left edge moves left  (d < 0)       -> expansion   (domain grows)
     right edge moves right (d > 0)      -> expansion
     left edge moves right / right edge
     moves left                          -> contraction (domain shrinks)

Output: results/tables/step03_boundary_movement_all_transitions.tsv
(one row per matched boundary pair; this replaces the processed
"H3K27me3_boundary_movement_ALL_TRANSITIONS.tsv" that was not in the repo).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import config


def nearest_index(query: np.ndarray, target_sorted: np.ndarray) -> np.ndarray:
    """
    For each query position, index of the nearest value in target_sorted.
    Ties are broken toward the left (smaller coordinate) neighbour so the
    result is deterministic.
    """
    right = np.searchsorted(target_sorted, query, side="left")
    right = np.clip(right, 0, len(target_sorted) - 1)
    left = np.clip(right - 1, 0, len(target_sorted) - 1)
    d_left = np.abs(query - target_sorted[left])
    d_right = np.abs(target_sorted[right] - query)
    return np.where(d_left <= d_right, left, right)


def reciprocal_pairs(pos_a: np.ndarray, pos_b: np.ndarray):
    """Return (index_in_a, index_in_b) for reciprocal nearest-neighbour pairs."""
    if len(pos_a) == 0 or len(pos_b) == 0:
        return np.array([], dtype=int), np.array([], dtype=int)
    order_a, order_b = np.argsort(pos_a, kind="stable"), np.argsort(pos_b, kind="stable")
    a_sorted, b_sorted = pos_a[order_a], pos_b[order_b]
    nn_ab = nearest_index(a_sorted, b_sorted)   # for each a -> b (sorted index)
    nn_ba = nearest_index(b_sorted, a_sorted)   # for each b -> a (sorted index)
    ia = np.arange(len(a_sorted))
    mutual = nn_ba[nn_ab] == ia
    return order_a[ia[mutual]], order_b[nn_ab[mutual]]


def classify(edge: np.ndarray, disp: np.ndarray, tol: int) -> np.ndarray:
    outward = np.where(edge == "left", disp < 0, disp > 0)
    return np.where(np.abs(disp) <= tol, "stationary",
                    np.where(outward, "expansion", "contraction"))


def match_transition(dom_a: pd.DataFrame, dom_b: pd.DataFrame,
                     max_dist: int = config.MAX_MATCH_DISTANCE_BP,
                     tol: int = config.STATIONARY_TOLERANCE_BP) -> pd.DataFrame:
    """Matched, classified boundary pairs for one transition A -> B."""
    rows = []
    for edge, col in (("left", "start"), ("right", "end")):
        for chrom in sorted(set(dom_a["chrom"]) & set(dom_b["chrom"])):
            pa = dom_a.loc[dom_a["chrom"] == chrom, col].to_numpy(np.int64)
            pb = dom_b.loc[dom_b["chrom"] == chrom, col].to_numpy(np.int64)
            ia, ib = reciprocal_pairs(pa, pb)
            if len(ia):
                rows.append(pd.DataFrame({"chrom": chrom, "edge": edge,
                                          "pos_from": pa[ia], "pos_to": pb[ib]}))
    cols = ["chrom", "edge", "pos_from", "pos_to", "displacement_bp", "movement"]
    if not rows:
        return pd.DataFrame(columns=cols)
    pairs = pd.concat(rows, ignore_index=True)
    pairs["displacement_bp"] = pairs["pos_to"] - pairs["pos_from"]
    pairs = pairs[pairs["displacement_bp"].abs() <= max_dist].copy()
    pairs["movement"] = classify(pairs["edge"].to_numpy(),
                                 pairs["displacement_bp"].to_numpy(), tol)
    return pairs[cols].sort_values(["chrom", "edge", "pos_from"]).reset_index(drop=True)


def track_all(domains: dict,
              max_dist: int = config.MAX_MATCH_DISTANCE_BP,
              tol: int = config.STATIONARY_TOLERANCE_BP,
              write: bool = True) -> pd.DataFrame:
    """Run match_transition for every mark and adjacent transition."""
    out = []
    for mark in config.SAMPLES:
        for day_a, day_b in config.TRANSITIONS:
            pairs = match_transition(domains[(mark, day_a)], domains[(mark, day_b)],
                                     max_dist=max_dist, tol=tol)
            pairs.insert(0, "transition", f"{day_a}_{day_b}")
            pairs.insert(0, "mark", mark)
            out.append(pairs)
    movement = pd.concat(out, ignore_index=True)
    if write:
        config.TABLE_DIR.mkdir(parents=True, exist_ok=True)
        movement.to_csv(config.TABLE_DIR / "step03_boundary_movement_all_transitions.tsv",
                        sep="\t", index=False)
    return movement


if __name__ == "__main__":
    from pipeline.step02_domains import build_all_domains
    mv = track_all(build_all_domains(write=False))
    print(mv.groupby(["mark", "transition", "movement"]).size().unstack(fill_value=0))
