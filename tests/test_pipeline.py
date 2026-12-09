"""
Unit tests with hand-checkable answers for the boundary pipeline.
Run from the repository root:  python -m pytest -q tests/
No internet or GEO data needed.
"""

import numpy as np
import pandas as pd

from pipeline.step02_domains import merge_intervals
from pipeline.step03_boundaries import reciprocal_pairs, match_transition, classify
from pipeline.step04_summarize_plot import bh_adjust, wilson_ci


def df(rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def test_merge_respects_gap_threshold():
    peaks = df([("chr1", 0, 100), ("chr1", 25_100, 25_200),   # gap 25,000 -> merge
                ("chr1", 50_201, 50_300),                      # gap 25,001 -> new domain
                ("chr2", 10, 20)])
    m = merge_intervals(peaks, 25_000)
    assert m[["chrom", "start", "end"]].values.tolist() == [
        ["chr1", 0, 25_200], ["chr1", 50_201, 50_300], ["chr2", 10, 20]]


def test_merge_handles_nested_peaks():
    # second peak is inside the first; third is near the FIRST peak's end
    peaks = df([("chr1", 0, 100_000), ("chr1", 10, 20), ("chr1", 110_000, 120_000)])
    m = merge_intervals(peaks, 25_000)
    assert m[["start", "end"]].values.tolist() == [[0, 120_000]]


def test_reciprocal_nearest_neighbour():
    a = np.array([100, 200, 1_000])
    b = np.array([110, 950, 5_000])
    ia, ib = reciprocal_pairs(a, b)
    pairs = sorted(zip(a[ia], b[ib]))
    # 100<->110 mutual; 200's nearest is 110 but 110 prefers 100 -> dropped;
    # 1000<->950 mutual; 5000's nearest is 1000, which prefers 950 -> dropped
    assert pairs == [(100, 110), (1_000, 950)]


def test_classification_rules():
    edge = np.array(["left", "left", "right", "right", "left"])
    disp = np.array([-10_000, 10_000, 10_000, -10_000, 4_999])
    assert classify(edge, disp, 5_000).tolist() == [
        "expansion", "contraction", "expansion", "contraction", "stationary"]


def test_match_transition_end_to_end():
    a = df([("chr1", 100_000, 200_000), ("chr1", 1_000_000, 1_100_000)])
    b = df([("chr1", 80_000, 190_000),        # left -20 kb (exp), right -10 kb (con)
            ("chr1", 1_002_000, 1_500_000)])  # left +2 kb (stat), right +400 kb (> 250 kb)
    m = match_transition(a, b, max_dist=250_000, tol=5_000)
    got = {(r.edge, r.pos_from): r.movement for r in m.itertuples()}
    assert got == {("left", 100_000): "expansion", ("right", 200_000): "contraction",
                   ("left", 1_000_000): "stationary"}


def test_stats_helpers():
    q = bh_adjust(np.array([0.01, 0.04, 0.03, 0.5]))
    assert np.allclose(q, [0.04, 0.0533333, 0.0533333, 0.5], atol=1e-6)
    lo, hi = wilson_ci(50, 100)
    assert abs(lo - 0.4038) < 1e-3 and abs(hi - 0.5962) < 1e-3


# ---------------------------------------------------------------- RNA steps
import pytest

from pipeline.limma_lite import moderated_contrasts
from pipeline.step07_promoter_k27_expression import covering_domain


def test_moderated_t_matches_inmoose_limma():
    """Our eBayes must equal limma (via its Python port) when that is installed."""
    limma = pytest.importorskip("inmoose.limma")
    rng = np.random.default_rng(0)
    groups = ["a", "a", "b", "b", "c", "c"]
    # gene-specific noise levels so the prior df is finite (realistic arrays)
    sd = rng.lognormal(-1.5, 0.6, (300, 1))
    X = pd.DataFrame(8 + rng.normal(0, 1, (300, 6)) * sd + rng.normal(0, 0.5, (300, 1)),
                     index=[f"g{i}" for i in range(300)], columns=[f"s{i}" for i in range(6)])
    ours = moderated_contrasts(X, groups, {"b_vs_a": ("b", "a"), "c_vs_b": ("c", "b")})
    design = pd.get_dummies(pd.Series(groups), dtype=float)
    design.index = X.columns
    fit = limma.lmFit(X, design)
    cm = pd.DataFrame([[-1.0, 0.0], [1.0, -1.0], [0.0, 1.0]],
                      index=fit.coefficients.columns, columns=["b_vs_a", "c_vs_b"])
    ref = limma.eBayes(limma.contrasts_fit(fit, cm))
    for k, name in enumerate(["b_vs_a", "c_vs_b"]):
        mine = ours.loc[ours["contrast"] == name, "t"].to_numpy()
        assert np.allclose(np.asarray(ref.t)[:, k], mine, atol=1e-8)


def test_moderated_t_detects_planted_change():
    rng = np.random.default_rng(1)
    X = pd.DataFrame(rng.normal(8, 0.2, (500, 4)), columns=list("wxyz"))
    X.iloc[:20, 2:] += 3          # 20 genes up in group B
    res = moderated_contrasts(X, ["A", "A", "B", "B"], {"B_vs_A": ("B", "A")})
    top = set(res.nsmallest(20, "P.Value")["gene"])
    assert top == set(range(20))


def test_tss_in_domain_half_open():
    dom = df([("chr1", 100, 200), ("chr1", 500, 600)])
    tss = pd.DataFrame({"chrom": ["chr1"] * 5 + ["chr2"],
                        "tss": [99, 100, 199, 200, 550, 150]})
    assert covering_domain(tss, dom).tolist() == [-1, 0, 0, -1, 1, -1]
