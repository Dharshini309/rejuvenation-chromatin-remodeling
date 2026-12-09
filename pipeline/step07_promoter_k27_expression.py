"""
Step 7 - Do genes whose promoters gain / lose H3K27me3 change expression the
way a repressive mark predicts?  (Fig 1B)

Same cells, same days: the ChIP-seq (GSE67520, steps 1-5) and the RNA
(GSE67462, step 6) come from one secondary-reprogramming time course, so a
gene can be followed in both layers across every transition.

For each gene (one TSS: the longest RefSeq transcript) and each transition
A -> B we ask whether its TSS lies inside an H3K27me3 domain (25-kb merged,
step 2) at A and at B:

    Gained K27me3   outside at A, inside at B   (domain spread over / formed at the promoter)
    Lost K27me3     inside at A, outside at B   (domain retreated / disappeared)
    No change       same status at A and B      (reference group)

Gains and losses are also labelled by HOW they happened:
    "edge"     the new (or old) domain overlaps a domain at the other day,
               i.e. a boundary moved across the promoter (links to Fig 1A)
    "de novo"  a domain appeared / disappeared with no overlapping domain

Prediction (H3K27me3 is repressive): log2FC(B vs A) is lower for Gained and
higher for Lost than for No-change genes.
Tests: two-sided Mann-Whitney U per transition and per phase (pooled
gene-transition records), Fisher's exact test for DEG enrichment
(Gained & down, Lost & up), BH-adjusted together.

Genome build check: the TSS annotation must be on the same assembly as the
peaks. With GENOME_BUILD = "auto" we download mm9 and mm10 RefSeq genes and
keep the build in which more promoters sit within 1 kb of an H3K27ac d0 peak
(an active-promoter mark); on the wrong build that fraction drops sharply.

Outputs
  results/tables/step07_genome_build_check.tsv
  results/tables/step07_gene_tss.tsv
  results/tables/step07_gene_transition_classes.tsv  (gene x transition, class, log2FC, DEG)
  results/tables/step07_class_tests.tsv
  results/figures/Fig1B_promoter_K27me3_vs_expression.png/.pdf
  results/figures/Fig1_combined.png/.pdf   (Fig 1A above Fig 1B)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, fisher_exact

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import config
from pipeline.step01_download import fetch_any
from pipeline.step02_domains import read_peaks
from pipeline.limma_lite import bh

MARK = "H3K27me3"
CLASS_ORDER = ["Gained K27me3", "No change", "Lost K27me3"]
CLASS_COLOR = {"Gained K27me3": "#6a4ce2", "No change": "#9a9a9a", "Lost K27me3": "#00b894"}


# --------------------------------------------------------------------------
# Gene TSS annotation and genome-build check
# --------------------------------------------------------------------------
def load_refgene(build: str) -> pd.DataFrame:
    """One TSS per gene symbol (0-based) from UCSC refGene, longest transcript."""
    path = config.ANNOT_DIR / f"refGene_{build}.txt.gz"
    fetch_any(config.REFGENE_URLS[build], path)
    cols = ["bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd",
            "exonCount", "exonStarts", "exonEnds", "score", "name2"]
    rg = pd.read_csv(path, sep="\t", header=None, usecols=range(13), names=cols)
    rg = rg[rg["chrom"].isin(config.KEEP_CHROMS)]
    rg["tss"] = np.where(rg["strand"] == "+", rg["txStart"], rg["txEnd"] - 1)
    rg["length"] = rg["txEnd"] - rg["txStart"]
    # genes annotated on more than one chromosome are ambiguous -> drop
    multi = rg.groupby("name2")["chrom"].nunique()
    rg = rg[rg["name2"].isin(multi[multi == 1].index)]
    rg = rg.sort_values("length", ascending=False).drop_duplicates("name2")
    return (rg.rename(columns={"name2": "SYMBOL", "name": "refseq"})
              [["SYMBOL", "refseq", "chrom", "strand", "tss"]].reset_index(drop=True))


def _frac_near(tss: pd.DataFrame, peaks: pd.DataFrame, window=1_000) -> float:
    hits = 0
    for chrom, g in tss.groupby("chrom"):
        p = peaks[peaks["chrom"] == chrom].sort_values("start")
        if p.empty:
            continue
        s, e = p["start"].to_numpy(), np.maximum.accumulate(p["end"].to_numpy())
        pos = g["tss"].to_numpy()
        i = np.searchsorted(s, pos + window, side="right") - 1   # last peak starting <= pos+w
        hits += int(((i >= 0) & (e[np.clip(i, 0, None)] >= pos - window)).sum())
    return hits / len(tss)


def choose_build() -> tuple:
    builds = ["mm9", "mm10"] if config.GENOME_BUILD == "auto" else [config.GENOME_BUILD]
    peaks = read_peaks(config.RAW_DIR / config.SAMPLES["H3K27ac"]["d0"][1])
    rows, tss = [], {}
    for b in builds:
        tss[b] = load_refgene(b)
        rows.append(dict(build=b, n_genes=len(tss[b]),
                         frac_TSS_within_1kb_of_H3K27ac_d0=_frac_near(tss[b], peaks)))
    check = pd.DataFrame(rows)
    best = check.sort_values("frac_TSS_within_1kb_of_H3K27ac_d0").iloc[-1]["build"]
    print(check.to_string(index=False))
    if len(builds) == 2:
        f = check.set_index("build")["frac_TSS_within_1kb_of_H3K27ac_d0"]
        if f.max() < 1.2 * f.min():
            print("  WARNING: builds are hard to tell apart; set config.GENOME_BUILD explicitly.")
    print(f"  -> using {best} gene coordinates")
    check["chosen"] = check["build"] == best
    return best, tss[best], check


# --------------------------------------------------------------------------
# Promoter coverage by domains
# --------------------------------------------------------------------------
def covering_domain(tss: pd.DataFrame, dom: pd.DataFrame) -> np.ndarray:
    """Row index (in dom) of the domain containing each TSS, or -1."""
    out = np.full(len(tss), -1)
    for chrom, d in dom.groupby("chrom"):
        d = d.sort_values("start")
        sel = np.where(tss["chrom"].to_numpy() == chrom)[0]
        if len(sel) == 0:
            continue
        pos = tss["tss"].to_numpy()[sel]
        i = np.searchsorted(d["start"].to_numpy(), pos, side="right") - 1
        ok = (i >= 0) & (pos < d["end"].to_numpy()[np.clip(i, 0, None)])
        out[sel[ok]] = d.index.to_numpy()[i[ok]]
    return out


def _overlaps_any(dom_rows: pd.DataFrame, other: pd.DataFrame) -> np.ndarray:
    """For each interval in dom_rows, does it overlap any interval in `other`?"""
    res = np.zeros(len(dom_rows), dtype=bool)
    for k, (chrom, s, e) in enumerate(dom_rows[["chrom", "start", "end"]].itertuples(index=False)):
        o = other[other["chrom"] == chrom]
        res[k] = bool(((o["start"] < e) & (o["end"] > s)).any())
    return res


def classify_genes(tss: pd.DataFrame, domains: dict, de: pd.DataFrame) -> pd.DataFrame:
    out = []
    for a, b in config.TRANSITIONS:
        da, db = domains[(MARK, a)], domains[(MARK, b)]
        ia, ib = covering_domain(tss, da), covering_domain(tss, db)
        cls = np.where((ia < 0) & (ib >= 0), "Gained K27me3",
              np.where((ia >= 0) & (ib < 0), "Lost K27me3", "No change"))
        status = np.where((ia >= 0) & (ib >= 0), "covered both",
                 np.where((ia < 0) & (ib < 0), "uncovered both", ""))
        mode = np.full(len(tss), "", dtype=object)
        g = cls == "Gained K27me3"
        if g.any():
            mode[g] = np.where(_overlaps_any(db.loc[ib[g]], da), "edge", "de novo")
        l = cls == "Lost K27me3"
        if l.any():
            mode[l] = np.where(_overlaps_any(da.loc[ia[l]], db), "edge", "de novo")
        out.append(tss.assign(transition=f"{a}_{b}", contrast=f"{b}_vs_{a}",
                              k27_class=cls, k27_mode=mode, nochange_status=status))
    cl = pd.concat(out, ignore_index=True)
    cl = cl.merge(de[["gene", "contrast", "logFC", "adj.P.Val", "DEG"]],
                  left_on=["SYMBOL", "contrast"], right_on=["gene", "contrast"],
                  how="inner").drop(columns="gene")
    phase_of = {t: ph for ph, ts in config.PHASES.items() for t in ts}
    cl["phase"] = cl["transition"].map(phase_of)
    return cl


def class_tests(cl: pd.DataFrame) -> pd.DataFrame:
    rows = []
    units = [("transition", t) for t in cl["transition"].unique()] + \
            [("phase", p) for p in config.PHASES]
    for level, name in units:
        sub = cl[cl[level] == name]
        ref = sub[sub["k27_class"] == "No change"]
        for cls, deg_dir in (("Gained K27me3", "down"), ("Lost K27me3", "up")):
            grp = sub[sub["k27_class"] == cls]
            r = dict(level=level, unit=name, k27_class=cls, n_genes=len(grp),
                     n_edge=int((grp["k27_mode"] == "edge").sum()),
                     median_log2FC=grp["logFC"].median(),
                     median_log2FC_nochange=ref["logFC"].median(),
                     expected_DEG=deg_dir)
            if len(grp) >= 3:
                r["p_mannwhitney"] = mannwhitneyu(grp["logFC"], ref["logFC"]).pvalue
                a = int((grp["DEG"] == deg_dir).sum())
                c = int((ref["DEG"] == deg_dir).sum())
                odds, p = fisher_exact([[a, len(grp) - a], [c, len(ref) - c]])
                r.update(n_concordant_DEG=a, frac_concordant=a / len(grp),
                         frac_concordant_nochange=c / len(ref), odds_ratio=odds, p_fisher=p)
            rows.append(r)
    t = pd.DataFrame(rows)
    # make sure every column exists even if some groups were too small to test
    for col in ("p_mannwhitney", "n_concordant_DEG", "frac_concordant",
                "frac_concordant_nochange", "odds_ratio", "p_fisher"):
        if col not in t.columns:
            t[col] = np.nan
    for col in ("p_mannwhitney", "p_fisher"):
        ok = t[col].notna()
        t.loc[ok, col.replace("p_", "q_")] = bh(t.loc[ok, col].to_numpy())
    return t


# --------------------------------------------------------------------------
# Fig 1B
# --------------------------------------------------------------------------
def _stars(q):
    return "" if not np.isfinite(q) else ("***" if q < 1e-3 else "**" if q < 1e-2 else "*" if q < 0.05 else "ns")


def plot_fig1b(cl: pd.DataFrame, tests: pd.DataFrame, ax=None):
    own = ax is None
    if own:
        fig, ax = plt.subplots(figsize=(8.2, 4.2), dpi=150)
    phases = list(config.PHASES)
    width, gap = 0.26, 0.04
    # y-range from the drawn whiskers (5th-95th percentile of every box)
    q = cl.groupby(["phase", "k27_class"])["logFC"].quantile([0.05, 0.95])
    lim = max(q.abs().max() * 1.15, 1.0)
    for pi, ph in enumerate(phases):
        sub = cl[cl["phase"] == ph]
        for ci, cls in enumerate(CLASS_ORDER):
            vals = sub.loc[sub["k27_class"] == cls, "logFC"].to_numpy()
            x = pi + (ci - 1) * (width + gap)
            if len(vals) == 0:
                continue
            bp = ax.boxplot(vals, positions=[x], widths=width, patch_artist=True,
                            showfliers=False, whis=(5, 95), manage_ticks=False)
            for patch in bp["boxes"]:
                patch.set(facecolor=CLASS_COLOR[cls], alpha=0.85 if cls != "No change" else 0.45,
                          edgecolor="#333333", linewidth=0.8)
            for k in ("whiskers", "caps"):
                for line in bp[k]:
                    line.set(color="#333333", linewidth=0.8)
            for line in bp["medians"]:
                line.set(color="white" if cls != "No change" else "#222222", linewidth=1.6)
            ax.text(x, -lim * 1.17, f"{len(vals):,}", ha="center", va="bottom",
                    fontsize=6.2, color="#555555")
            if cls != "No change":
                q = tests.query("level == 'phase' and unit == @ph and k27_class == @cls")["q_mannwhitney"]
                if len(q):
                    ax.text(x, np.nanpercentile(vals, 95) + 0.04 * lim, _stars(q.iloc[0]),
                            ha="center", va="bottom", fontsize=8, color="#333333")
    ax.axhline(0, color="#888888", lw=0.8, ls=":")
    ax.set_xticks(range(len(phases)), [p.replace(" ", "\n", 1) for p in phases], fontsize=8.5)
    ax.set_xlim(-0.6, len(phases) - 0.4)
    ax.set_ylim(-lim * 1.2, lim * 1.2)
    ax.set_ylabel("Expression change, log2FC\n(later vs earlier day, same transition)", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color="#ececec", lw=0.6)
    handles = [plt.Rectangle((0, 0), 1, 1, color=CLASS_COLOR[c], alpha=0.85) for c in CLASS_ORDER]
    labels = ["Promoter gained H3K27me3", "No change in coverage", "Promoter lost H3K27me3"]
    ax.legend(handles, labels, frameon=False, fontsize=8, loc="upper center",
              ncol=3, bbox_to_anchor=(0.5, 1.14))
    if own:
        fig.text(0.01, 0.005, "Boxes: IQR, whiskers 5-95th percentile. Stars: BH q of two-sided "
                 "Mann-Whitney vs no-change genes (*<0.05, **<0.01, ***<0.001). "
                 "Gene-transition records pooled within phase.", fontsize=6.6, color="#555555")
        fig.tight_layout(rect=(0, 0.03, 1, 1))
    return ax


def run_step7(domains: dict, de: pd.DataFrame, summary_fig1a: pd.DataFrame = None, write=True):
    build, tss, check = choose_build()
    cl = classify_genes(tss, domains, de)
    # --- diagnostics: how many genes link chromatin to expression?
    n_expr = de["gene"].nunique()
    n_link = cl["SYMBOL"].nunique()
    print(f"  genes with TSS ({build}): {len(tss):,} | genes with expression: {n_expr:,} | "
          f"matched: {n_link:,}")
    print("  gene-transition records per class:")
    print(cl.groupby(["transition", "k27_class"], sort=False).size().unstack(fill_value=0).to_string())
    if n_link < 1000:
        raise RuntimeError(
            f"Only {n_link} genes matched between RefSeq symbols and array symbols. "
            f"Examples - RefSeq: {tss['SYMBOL'].head(5).tolist()}, "
            f"array: {de['gene'].drop_duplicates().head(5).tolist()}")
    covered = (cl["k27_class"] != "No change").sum()
    if covered == 0:
        raise RuntimeError("No promoter changed H3K27me3 coverage in any transition: check that "
                           "the domains (step 2) are non-empty and on the same build as the genes.")
    tests = class_tests(cl)
    print(tests.query("level == 'phase'")[["unit", "k27_class", "n_genes", "n_edge", "median_log2FC",
                                            "median_log2FC_nochange", "q_mannwhitney",
                                            "frac_concordant", "q_fisher"]]
          .to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    if write:
        config.TABLE_DIR.mkdir(parents=True, exist_ok=True)
        config.FIG_DIR.mkdir(parents=True, exist_ok=True)
        check.to_csv(config.TABLE_DIR / "step07_genome_build_check.tsv", sep="\t", index=False)
        tss.assign(build=build).to_csv(config.TABLE_DIR / "step07_gene_tss.tsv", sep="\t", index=False)
        cl.to_csv(config.TABLE_DIR / "step07_gene_transition_classes.tsv", sep="\t",
                  index=False, float_format="%.5g")
        tests.to_csv(config.TABLE_DIR / "step07_class_tests.tsv", sep="\t",
                     index=False, float_format="%.5g")
        fig = plt.figure(figsize=(8.2, 4.2), dpi=150)
        plot_fig1b(cl, tests, ax=fig.add_subplot(111))
        fig.text(0.01, 0.005, "Boxes: IQR, whiskers 5-95th percentile; numbers above the axis = gene-transition records. "
                 "Stars: BH q, two-sided Mann-Whitney vs no-change genes (*<0.05, **<0.01, ***<0.001).",
                 fontsize=6.6, color="#555555")
        fig.tight_layout(rect=(0, 0.03, 1, 1))
        stem = config.FIG_DIR / "Fig1B_promoter_K27me3_vs_expression"
        fig.savefig(f"{stem}.png", dpi=300)
        fig.savefig(f"{stem}.pdf")
        plt.close(fig)
        if summary_fig1a is not None:
            from pipeline.step04_summarize_plot import plot_expansion_fraction
            fig, (a1, a2) = plt.subplots(2, 1, figsize=(8.2, 8.6), dpi=150)
            plot_expansion_fraction(summary_fig1a, ax=a1)
            plot_fig1b(cl, tests, ax=a2)
            for a, lab in ((a1, "A"), (a2, "B")):
                a.text(-0.1, 1.08, lab, transform=a.transAxes, fontsize=14, fontweight="bold")
            fig.tight_layout(h_pad=3)
            fig.savefig(config.FIG_DIR / "Fig1_combined.png", dpi=300)
            fig.savefig(config.FIG_DIR / "Fig1_combined.pdf")
            plt.close(fig)
    return cl, tests, build
