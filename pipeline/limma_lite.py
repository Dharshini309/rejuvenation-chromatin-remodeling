"""
Minimal re-implementation of the limma moderated t-test (Smyth 2004,
Stat Appl Genet Mol Biol 3:3) for a one-factor group-means design:

    lmFit(~0 + group) -> contrasts.fit(successive contrasts) -> eBayes()

This keeps the pipeline pure-Python (no R needed in CoCalc). It reproduces
limma's empirical-Bayes variance shrinkage:

  * per-gene residual variance s2 with residual df d
  * prior (d0, s0^2) estimated by moment matching of log(s2)  [fitFDist]
  * posterior variance  s2_post = (d0*s0^2 + d*s2) / (d0 + d)    [squeezeVar]
  * moderated t = contrast / sqrt(s2_post * unscaled_var), df = d + d0
  * BH-adjusted p-values within each contrast (topTable default)

It was checked against the inmoose port of limma (tests/test_limma_lite.py).
"""

import numpy as np
import pandas as pd
from scipy.special import digamma, polygamma
from scipy.stats import t as t_dist


def _trigamma(x):
    return polygamma(1, x)


def _trigamma_inverse(y, tol=1e-8, max_iter=50):
    """Solve trigamma(x) = y for x (Newton's method, as in limma)."""
    y = np.asarray(y, dtype=float)
    x = np.where(y > 1e7, 1 / np.sqrt(y), np.where(y < 1e-6, 1 / y, 0.5 + 1 / y))
    for _ in range(max_iter):
        tri = _trigamma(x)
        dif = tri * (1 - tri / y) / polygamma(2, x)
        x = x + dif
        if np.all(-dif / x < tol):
            break
    return x


def fit_f_dist(s2: np.ndarray, df: float):
    """Moment estimate of prior df (d0) and prior variance (s0^2)."""
    s2 = np.maximum(s2, 1e-5 * np.median(s2))  # guard exact zeros, as limma does
    z = np.log(s2)
    e = z - digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - _trigamma(df / 2)
    if evar > 0:
        d0 = 2 * _trigamma_inverse(evar)
        s0_2 = np.exp(emean + digamma(d0 / 2) - np.log(d0 / 2))
    else:  # no extra variability between genes: infinite prior df
        d0, s0_2 = np.inf, np.exp(emean)
    return float(d0), float(s0_2)


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1)
    return out


def moderated_contrasts(expr: pd.DataFrame, groups: list, contrasts: dict) -> pd.DataFrame:
    """
    expr      genes x samples, log2 scale
    groups    group label for each column of expr
    contrasts {name: (group_B, group_A)} meaning log2FC = mean(B) - mean(A)

    Returns a long table: gene, contrast, logFC, AveExpr, t, P.Value, adj.P.Val
    """
    X = expr.to_numpy(float)
    groups = np.asarray(groups)
    levels = list(dict.fromkeys(groups))
    means = np.column_stack([X[:, groups == g].mean(axis=1) for g in levels])
    n_per = np.array([(groups == g).sum() for g in levels])
    resid = X - means[:, [levels.index(g) for g in groups]]
    df_res = X.shape[1] - len(levels)
    s2 = (resid ** 2).sum(axis=1) / df_res

    d0, s0_2 = fit_f_dist(s2, df_res)
    if np.isinf(d0):
        s2_post, df_total = np.full_like(s2, s0_2), np.inf
    else:
        s2_post = (d0 * s0_2 + df_res * s2) / (d0 + df_res)
        df_total = d0 + df_res
    df_total = min(df_total, df_res * X.shape[0])  # limma caps at pooled df

    ave = X.mean(axis=1)
    out = []
    for name, (g_b, g_a) in contrasts.items():
        ib, ia = levels.index(g_b), levels.index(g_a)
        lfc = means[:, ib] - means[:, ia]
        unscaled = 1 / n_per[ib] + 1 / n_per[ia]
        tstat = lfc / np.sqrt(s2_post * unscaled)
        p = 2 * t_dist.sf(np.abs(tstat), df_total)
        out.append(pd.DataFrame({"gene": expr.index, "contrast": name, "logFC": lfc,
                                 "AveExpr": ave, "t": tstat, "P.Value": p,
                                 "adj.P.Val": bh(p)}))
    res = pd.concat(out, ignore_index=True)
    res.attrs.update(prior_df=d0, prior_var=s0_2, residual_df=df_res)
    return res
