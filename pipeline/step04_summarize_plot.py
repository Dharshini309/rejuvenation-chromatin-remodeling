"""
Step 4 - Summarise boundary movement and draw the display item.

For each mark and transition we count expanding vs contracting boundaries
among the NON-stationary matched pairs and report

    expansion fraction = n_expansion / (n_expansion + n_contraction)

Statistics
----------
Under the null hypothesis that domains are as likely to grow as to shrink,
n_expansion ~ Binomial(n_moving, 0.5). We report a two-sided exact binomial
test per transition, Benjamini-Hochberg-adjusted across all transitions of
both marks, and a 95% Wilson confidence interval for the fraction (drawn as
error bars). Note: boundaries along one chromosome are not fully independent,
so p-values are best read as a descriptive measure of how far each fraction
is from 0.5, not as a formal test of a causal process.

Outputs
-------
results/tables/step04_expansion_fraction_summary.tsv
results/tables/step04_writeup_comparison.tsv
results/figures/Fig1_boundary_expansion_fraction.png / .pdf   <- display item
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")  # headless: works in CoCalc terminals and notebooks
import matplotlib.pyplot as plt
from scipy.stats import binomtest

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import config

# Two categorical colours (blue, orange) from a colour-blind-checked palette;
# marks are also told apart by marker shape and line style.
STYLE = {
    "H3K27me3": dict(color="#257de0", marker="o", ls="-"),
    "H3K27ac": dict(color="#f47230", marker="s", ls="--"),
}
PHASE_SHADE = {"Early contraction": "#eef3fb", "Intermediate expansion": "#fdf1ea",
               "Late contraction": "#eef3fb", "iPSC reference": "#f4f4f4"}


def bh_adjust(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def wilson_ci(k: int, n: int, z: float = 1.959964):
    if n == 0:
        return np.nan, np.nan
    phat = k / n
    denom = 1 + z**2 / n
    centre = (phat + z**2 / (2 * n)) / denom
    half = z * np.sqrt(phat * (1 - phat) / n + z**2 / (4 * n**2)) / denom
    return centre - half, centre + half


def summarise(movement: pd.DataFrame, write: bool = True) -> pd.DataFrame:
    rows = []
    phase_of = {t: ph for ph, ts in config.PHASES.items() for t in ts}
    for mark in config.SAMPLES:
        for a, b in config.TRANSITIONS:
            t = f"{a}_{b}"
            m = movement[(movement["mark"] == mark) & (movement["transition"] == t)]
            n_exp = int((m["movement"] == "expansion").sum())
            n_con = int((m["movement"] == "contraction").sum())
            n_sta = int((m["movement"] == "stationary").sum())
            n_mov = n_exp + n_con
            lo, hi = wilson_ci(n_exp, n_mov)
            p = binomtest(n_exp, n_mov, 0.5).pvalue if n_mov else np.nan
            rows.append(dict(mark=mark, transition=t, phase=phase_of[t],
                             n_matched=len(m), n_stationary=n_sta,
                             n_expansion=n_exp, n_contraction=n_con,
                             expansion_fraction=n_exp / n_mov if n_mov else np.nan,
                             ci95_low=lo, ci95_high=hi,
                             median_abs_shift_kb=m.loc[m["movement"] != "stationary",
                                                       "displacement_bp"].abs().median() / 1e3,
                             p_binom=p))
    s = pd.DataFrame(rows)
    ok = s["p_binom"].notna()
    s.loc[ok, "q_BH"] = bh_adjust(s.loc[ok, "p_binom"].to_numpy())
    if write:
        config.TABLE_DIR.mkdir(parents=True, exist_ok=True)
        s.to_csv(config.TABLE_DIR / "step04_expansion_fraction_summary.tsv",
                 sep="\t", index=False, float_format="%.6g")
    return s


def compare_to_writeup(summary: pd.DataFrame, write: bool = True) -> pd.DataFrame:
    """Side-by-side check of recomputed % vs the numbers typed in the draft."""
    rows = []
    for mark, vals in config.WRITEUP_EXPANSION_PCT.items():
        for t, pct in vals.items():
            new = summary.loc[(summary["mark"] == mark) & (summary["transition"] == t),
                              "expansion_fraction"].iloc[0] * 100
            rows.append(dict(mark=mark, transition=t, writeup_pct=pct,
                             recomputed_pct=round(new, 1), difference=round(new - pct, 1)))
    cmp = pd.DataFrame(rows)
    if write:
        cmp.to_csv(config.TABLE_DIR / "step04_writeup_comparison.tsv", sep="\t", index=False)
    return cmp


def plot_expansion_fraction(summary: pd.DataFrame, out_stem: Path = None, ax=None):
    """
    Display item (Fig 1A): expansion fraction per transition for both marks.
    If `ax` is given, draw into it (used for the combined Fig 1) and do not save.
    """
    trans = [f"{a}_{b}" for a, b in config.TRANSITIONS]
    labels = [t.replace("_", "→") for t in trans]
    x = np.arange(len(trans))

    own_figure = ax is None
    if own_figure:
        fig, ax = plt.subplots(figsize=(8.2, 4.4), dpi=150)

    # Phase bands drawn behind the data, labelled along the top.
    for phase, ts in config.PHASES.items():
        idx = [trans.index(t) for t in ts]
        ax.axvspan(min(idx) - 0.5, max(idx) + 0.5, color=PHASE_SHADE[phase], zorder=0, lw=0)
        ax.text(np.mean(idx), 1.02, phase, ha="center", va="bottom", fontsize=8,
                color="#555555", transform=ax.get_xaxis_transform())

    ax.axhline(0.5, color="#888888", lw=1, ls=":", zorder=1)
    ax.text(len(trans) - 0.55, 0.505, "no bias", fontsize=7.5, color="#777777",
            va="bottom", ha="right")

    offset = {"H3K27me3": -0.08, "H3K27ac": 0.08}
    for mark, st in STYLE.items():
        d = summary[summary["mark"] == mark].set_index("transition").loc[trans]
        y = d["expansion_fraction"].to_numpy()
        yerr = np.vstack([y - d["ci95_low"].to_numpy(), d["ci95_high"].to_numpy() - y])
        xs = x + offset[mark]
        ax.errorbar(xs, y, yerr=yerr, color=st["color"], marker=st["marker"],
                    ls=st["ls"], lw=2, ms=6, capsize=2.5, elinewidth=1, zorder=3,
                    markeredgecolor="white", markeredgewidth=0.8, label=mark)
        # asterisk = BH q < 0.05 vs 50:50
        for xi, yi, hi, q in zip(xs, y, d["ci95_high"], d["q_BH"]):
            if q < 0.05:
                ax.text(xi, hi + 0.015, "*", ha="center", va="bottom",
                        fontsize=10, color="#333333")

    ax.set_xticks(x, labels, fontsize=9)
    ax.set_xlim(-0.5, len(trans) - 0.5)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Expansion fraction\n(expanding / all moving boundaries)", fontsize=9.5)
    ax.set_xlabel("Adjacent time-point transition (days of OSKM; iPSC = established line)",
                  fontsize=9)
    ax.tick_params(axis="y", labelsize=9)
    ax.grid(axis="y", color="#e5e5e5", lw=0.6, zorder=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=9, loc="lower left", ncol=2)
    if not own_figure:
        return ax
    fig.text(0.01, 0.005,
             f"GSE67520 peaks merged at {config.MERGE_DISTANCE_BP // 1000} kb; reciprocal "
             f"nearest-edge matching ≤{config.MAX_MATCH_DISTANCE_BP // 1000} kb; "
             f"|shift| ≤{config.STATIONARY_TOLERANCE_BP // 1000} kb = stationary. "
             "Bars: 95% Wilson CI. *: BH q<0.05, binomial test vs 0.5.",
             fontsize=6.8, color="#555555")
    fig.tight_layout(rect=(0, 0.03, 1, 0.97))

    if out_stem is None:
        config.FIG_DIR.mkdir(parents=True, exist_ok=True)
        out_stem = config.FIG_DIR / "Fig1_boundary_expansion_fraction"
    fig.savefig(f"{out_stem}.png", dpi=300)
    fig.savefig(f"{out_stem}.pdf")
    return fig


if __name__ == "__main__":
    mv = pd.read_csv(config.TABLE_DIR / "step03_boundary_movement_all_transitions.tsv", sep="\t")
    s = summarise(mv)
    print(s.to_string(index=False))
    print(compare_to_writeup(s).to_string(index=False))
    plot_expansion_fraction(s)
