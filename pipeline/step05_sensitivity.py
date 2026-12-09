"""
Step 5 - Robustness of the contraction / expansion / contraction pattern.

The 25-kb merge distance and 5-kb stationary tolerance are analyst choices.
Here we re-run steps 2-4 for H3K27me3 over a small grid of both parameters
and record the expansion fraction per transition. If the three-phase
pattern only appeared at one parameter setting it would not be a robust
finding; this step makes that visible.

Outputs
-------
results/tables/step05_sensitivity_H3K27me3.tsv
results/figures/FigS1_sensitivity_H3K27me3.png
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import config
from pipeline.step02_domains import read_peaks, merge_intervals
from pipeline.step03_boundaries import match_transition

MARK = "H3K27me3"


def run_sensitivity(write: bool = True) -> pd.DataFrame:
    peaks = {day: read_peaks(config.RAW_DIR / fname)
             for day, (_, fname) in config.SAMPLES[MARK].items()}
    rows = []
    for merge_bp in config.SENSITIVITY_MERGE_BP:
        dom = {day: merge_intervals(p, merge_bp) for day, p in peaks.items()}
        for tol in config.SENSITIVITY_STATIONARY_BP:
            for a, b in config.TRANSITIONS:
                m = match_transition(dom[a], dom[b], tol=tol)
                n_exp = (m["movement"] == "expansion").sum()
                n_con = (m["movement"] == "contraction").sum()
                rows.append(dict(merge_kb=merge_bp // 1000, stationary_kb=tol // 1000,
                                 transition=f"{a}_{b}", n_moving=n_exp + n_con,
                                 expansion_fraction=n_exp / (n_exp + n_con)
                                 if n_exp + n_con else np.nan))
    sens = pd.DataFrame(rows)
    if write:
        config.TABLE_DIR.mkdir(parents=True, exist_ok=True)
        sens.to_csv(config.TABLE_DIR / f"step05_sensitivity_{MARK}.tsv", sep="\t", index=False)
    return sens


def plot_sensitivity(sens: pd.DataFrame):
    trans = [f"{a}_{b}" for a, b in config.TRANSITIONS]
    sens = sens.assign(setting=sens["merge_kb"].astype(str) + " kb merge / ±"
                       + sens["stationary_kb"].astype(str) + " kb")
    mat = sens.pivot(index="setting", columns="transition", values="expansion_fraction")[trans]
    order = [f"{m // 1000} kb merge / ±{s // 1000} kb"
             for m in config.SENSITIVITY_MERGE_BP for s in config.SENSITIVITY_STATIONARY_BP]
    mat = mat.loc[order]

    fig, ax = plt.subplots(figsize=(8, 3.8), dpi=150)
    # diverging map centred on 0.5: blue = contraction-biased, orange = expansion-biased
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    cmap = LinearSegmentedColormap.from_list("div", ["#1757ac", "#f2f2f2", "#c4511a"])
    im = ax.imshow(mat.to_numpy(), cmap=cmap, norm=TwoSlopeNorm(0.5, 0.0, 1.0), aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax.text(j, i, f"{mat.iat[i, j]:.2f}", ha="center", va="center", fontsize=7.5)
    ax.set_xticks(range(len(trans)), [t.replace("_", "→") for t in trans], fontsize=8.5)
    ax.set_yticks(range(len(order)), order, fontsize=8)
    ax.set_title(f"{MARK} expansion fraction across merge / stationary settings "
                 f"(default: {config.MERGE_DISTANCE_BP // 1000} kb / ±"
                 f"{config.STATIONARY_TOLERANCE_BP // 1000} kb)", fontsize=9.5, loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label("expansion fraction", fontsize=8)
    fig.tight_layout()
    config.FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(config.FIG_DIR / f"FigS1_sensitivity_{MARK}.png", dpi=300)
    return fig


if __name__ == "__main__":
    s = run_sensitivity()
    plot_sensitivity(s)
    print(s.pivot_table(index=["merge_kb", "stationary_kb"], columns="transition",
                        values="expansion_fraction").round(3).to_string())
