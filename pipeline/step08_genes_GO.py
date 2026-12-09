"""
Step 8 - Which genes follow the H3K27me3 rule in each phase, and what do
they do?  (Fig 2)

Concordant ("rule-following") genes, per transition, from step 7:
    Silenced      promoter GAINED H3K27me3 and the gene is a DEG DOWN
    De-repressed  promoter LOST H3K27me3   and the gene is a DEG UP
Genes are pooled into one set per phase and direction (union over the
transitions of that phase).

GO Biological Process over-representation for each set:
  * annotations: MGI GO annotation file (mgi.gaf), "NOT" annotations removed,
    each gene's terms propagated to all ancestors (is_a + part_of, go-basic.obo)
  * universe: genes that have a TSS, expression data, and >= 1 BP annotation
  * terms with 10-500 universe genes; one-sided hypergeometric test;
    BH within each gene set (as clusterProfiler::enricher does)
  * sets with fewer than config.GO_MIN_SET genes are listed, not tested
GO files change over time: the version date of the ontology is written to
step08_GO_versions.tsv so the exact release can be cited.

Outputs
  results/tables/step08_concordant_genes.tsv
  results/tables/step08_GO_BP_enrichment.tsv
  results/tables/step08_GO_versions.tsv
  results/figures/Fig2_concordant_genes_GO.png/.pdf
"""

import gzip
import sys
import textwrap
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import hypergeom

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import config
from pipeline.step01_download import fetch_any
from pipeline.limma_lite import bh

PHASES_FIG = ["Early contraction", "Intermediate expansion", "Late contraction"]
DIRS = {"Silenced": ("Gained K27me3", "down"), "De-repressed": ("Lost K27me3", "up")}
DIR_COLOR = {"Silenced": "#6a4ce2", "De-repressed": "#00b894"}


# --------------------------------------------------------------------------
# Gene Ontology
# --------------------------------------------------------------------------
def read_obo(path: Path):
    """Return (term_name dict, BP parent dict, version string)."""
    names, namespace, parents, version = {}, {}, defaultdict(set), ""
    cur, obsolete, in_term = None, False, False
    with open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip()
            if line.startswith("["):
                if cur and obsolete:
                    names.pop(cur, None)
                in_term, cur, obsolete = line == "[Term]", None, False
                continue
            if not in_term or not line:
                continue
            key, _, val = line.partition(": ")
            if key == "id":
                cur = val
            elif key == "name":
                names[cur] = val
            elif key == "namespace":
                namespace[cur] = val
            elif key == "is_obsolete" and val == "true":
                obsolete = True
            elif key == "is_a":
                parents[cur].add(val.split()[0])
            elif key == "relationship" and val.startswith("part_of "):
                parents[cur].add(val.split()[1])
    if cur and obsolete:
        names.pop(cur, None)
    bp = {t for t, ns in namespace.items() if ns == "biological_process" and t in names}
    return {t: names[t] for t in bp}, {t: parents[t] & bp for t in bp}, version


def ancestors_fn(parents):
    memo = {}

    def anc(t):
        if t not in memo:
            out = {t}
            for p in parents.get(t, ()):
                out |= anc(p)
            memo[t] = out
        return memo[t]
    return anc


def read_gaf(path: Path, bp_terms: set):
    """symbol -> set(direct BP terms); synonym -> symbol (unique synonyms only)."""
    direct, syn = defaultdict(set), defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 11 or f[8] != "P" or "NOT" in f[3] or f[4] not in bp_terms:
                continue
            direct[f[2]].add(f[4])
            for s in f[10].split("|"):
                if s:
                    syn[s].add(f[2])
    syn_unique = {s: next(iter(v)) for s, v in syn.items() if len(v) == 1}
    return direct, syn_unique


def gene_to_terms(genes, direct, syn, anc):
    out = {}
    for g in genes:
        key = g if g in direct else syn.get(g)
        if key in direct:
            terms = set()
            for t in direct[key]:
                terms |= anc(t)
            out[g] = terms
    return out


def enrich(gene_set, universe_terms: dict, names: dict):
    universe = set(universe_terms)
    hits = [g for g in gene_set if g in universe]
    N, n = len(universe), len(hits)
    term_genes = defaultdict(list)
    for g, terms in universe_terms.items():
        for t in terms:
            term_genes[t].append(g)
    hit_set, rows = set(hits), []
    for t, members in term_genes.items():
        K = len(members)
        if not (config.GO_MIN_SIZE <= K <= config.GO_MAX_SIZE):
            continue
        overlap = sorted(hit_set.intersection(members))
        if not overlap:
            continue
        k = len(overlap)
        rows.append(dict(GO_id=t, term=names.get(t, t), set_size=n, term_size=K, overlap=k,
                         gene_ratio=k / n, fold_enrichment=(k / n) / (K / N),
                         p_value=hypergeom.sf(k - 1, N, K, n), genes=",".join(overlap)))
    res = pd.DataFrame(rows)
    if res.empty:
        return res
    res["q_BH"] = bh(res["p_value"].to_numpy())
    return res.sort_values("p_value").reset_index(drop=True)


# --------------------------------------------------------------------------
def concordant_sets(cl: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for direction, (cls, deg) in DIRS.items():
        hit = cl[(cl["k27_class"] == cls) & (cl["DEG"] == deg)]
        rows.append(hit.assign(direction=direction))
    out = pd.concat(rows, ignore_index=True)
    return out[["phase", "direction", "transition", "SYMBOL", "chrom", "tss", "k27_mode",
                "logFC", "adj.P.Val"]].sort_values(["phase", "direction", "logFC"])


def run_go(conc: pd.DataFrame, universe_genes, write=True) -> pd.DataFrame:
    obo = config.ANNOT_DIR / "go-basic.obo"
    gaf = config.ANNOT_DIR / "mgi.gaf.gz"
    fetch_any(config.GO_OBO_URLS, obo)
    fetch_any(config.GO_GAF_URLS, gaf)
    names, parents, version = read_obo(obo)
    direct, syn = read_gaf(gaf, set(names))
    uni = gene_to_terms(universe_genes, direct, syn, ancestors_fn(parents))
    print(f"  GO release {version}: {len(uni):,}/{len(set(universe_genes)):,} universe genes "
          f"have BP annotation")
    results = []
    for (phase, direction), g in conc.groupby(["phase", "direction"]):
        genes = sorted(set(g["SYMBOL"]))
        if len(genes) < config.GO_MIN_SET:
            print(f"  {phase} / {direction}: {len(genes)} genes - too few for GO")
            continue
        res = enrich(genes, uni, names)
        if not res.empty:
            results.append(res.assign(phase=phase, direction=direction))
    go = pd.concat(results, ignore_index=True) if results else pd.DataFrame()
    if write:
        go.to_csv(config.TABLE_DIR / "step08_GO_BP_enrichment.tsv", sep="\t",
                  index=False, float_format="%.4g")
        pd.DataFrame([dict(file="go-basic.obo", data_version=version),
                      dict(file="mgi.gaf.gz", data_version="see file header")]) \
            .to_csv(config.TABLE_DIR / "step08_GO_versions.tsv", sep="\t", index=False)
    return go


# --------------------------------------------------------------------------
# Fig 2
# --------------------------------------------------------------------------
def plot_fig2(conc: pd.DataFrame, go: pd.DataFrame, expr: pd.DataFrame, n_label=8):
    sets = [(p, d) for p in PHASES_FIG for d in DIRS]
    # ---- panel A: expression trajectories of the strongest concordant genes
    stage_means = expr.T.groupby(lambda c: c.split("_rep")[0]).mean().T[config.TIMEPOINTS]
    z = stage_means.sub(stage_means.mean(axis=1), axis=0).div(stage_means.std(axis=1) + 1e-9, axis=0)
    rows, row_set = [], []
    for p, d in sets:
        g = conc[(conc["phase"] == p) & (conc["direction"] == d)]
        top = (g.assign(a=g["logFC"].abs()).sort_values("a", ascending=False)
                .drop_duplicates("SYMBOL").head(n_label)["SYMBOL"].tolist())
        top = [t for t in top if t in z.index and t not in rows]
        rows += top
        row_set += [(p, d)] * len(top)

    go_rows = []
    if not go.empty:
        for p, d in sets:
            g = go[(go["phase"] == p) & (go["direction"] == d)].head(config.GO_TOP_TERMS)
            go_rows.append(g)
    go_top = pd.concat(go_rows, ignore_index=True) if go_rows else pd.DataFrame()

    h = max(6.0, 0.17 * max(len(rows), 1) + 2.2, 0.27 * max(len(go_top), 1) + 2.2)
    fig = plt.figure(figsize=(14, h), dpi=150)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.7], wspace=0.55)
    ax_hm = fig.add_subplot(gs[0])

    if rows:
        cmap = LinearSegmentedColormap.from_list("div", ["#1757ac", "#f4f4f4", "#c4511a"])
        im = ax_hm.imshow(z.loc[rows].to_numpy(), aspect="auto", cmap=cmap, vmin=-2.2, vmax=2.2)
        ax_hm.set_yticks(range(len(rows)), rows, fontsize=6.8)
        for lab, (p, d) in zip(ax_hm.get_yticklabels(), row_set):
            lab.set_color(DIR_COLOR[d])          # gene name coloured by direction
        ax_hm.set_xticks(range(len(config.TIMEPOINTS)), config.TIMEPOINTS, fontsize=8, rotation=45)
        # block separators + block labels on the right-hand side
        codes = np.array([sets.index(s_) for s_ in row_set])
        for k, (p, d) in enumerate(sets):
            idx = np.where(codes == k)[0]
            if len(idx):
                ax_hm.axhline(idx.max() + 0.5, color="white", lw=2)
                ax_hm.text(len(config.TIMEPOINTS) - 0.3, idx.mean(), f"{p}\n{d}",
                           ha="left", va="center", fontsize=7, color=DIR_COLOR[d])
        cax = ax_hm.inset_axes([0.0, -0.16, 1.0, 0.025])
        cb = fig.colorbar(im, cax=cax, orientation="horizontal")
        cb.set_label("expression, row z-score (stage mean)", fontsize=7.5)
        cb.ax.tick_params(labelsize=7)
    ax_hm.set_title("A  Concordant genes (top by |log2FC| per set)", loc="left",
                    fontsize=10, fontweight="bold")

    # ---- panel B: GO BP dot plot
    ax_go = fig.add_subplot(gs[1])
    if go_top.empty:
        ax_go.text(0.5, 0.5, "No GO term tested\n(gene sets too small)", ha="center", va="center")
        ax_go.axis("off")
    else:
        labels = [textwrap.shorten(t, 55, placeholder="…") for t in go_top["term"]]
        y = np.arange(len(go_top))[::-1]
        xs = [sets.index((p, d)) for p, d in zip(go_top["phase"], go_top["direction"])]
        sig = go_top["q_BH"] < 0.05
        logp = -np.log10(go_top["p_value"])
        sc = ax_go.scatter(xs, y, s=18 + 9 * go_top["overlap"], c=logp, cmap="viridis_r",
                           edgecolors=np.where(sig, "#222222", "#bbbbbb"), linewidths=0.8,
                           vmin=0, vmax=max(4, logp.max()))
        ax_go.scatter(np.array(xs)[~sig.to_numpy()], y[~sig.to_numpy()], s=8, c="white", zorder=3)
        ax_go.set_yticks(y, labels, fontsize=7.2)
        ax_go.yaxis.tick_right()
        ax_go.set_xticks(range(len(sets)), [f"{p.split()[0]}\n{p.split()[1]}\n{d}" for p, d in sets],
                         fontsize=7.2)
        ax_go.set_xlim(-0.6, len(sets) - 0.4)
        ax_go.grid(color="#eeeeee", lw=0.6)
        cb = fig.colorbar(sc, cax=ax_go.inset_axes([0.0, -0.2, 0.6, 0.025]), orientation="horizontal")
        cb.set_label("-log10 p (hypergeometric); white centre = not significant after BH (q ≥ 0.05)",
                     fontsize=7.2)
        cb.ax.tick_params(labelsize=7)
    ax_go.set_title("B  GO Biological Process (dot size = genes in term)",
                    loc="left", fontsize=10, fontweight="bold")
    fig.subplots_adjust(left=0.07, right=0.72, top=0.95, bottom=0.14)
    config.FIG_DIR.mkdir(parents=True, exist_ok=True)
    stem = config.FIG_DIR / "Fig2_concordant_genes_GO"
    fig.savefig(f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def run_step8(cl: pd.DataFrame, expr: pd.DataFrame, write=True):
    conc = concordant_sets(cl)
    print(conc.groupby(["phase", "direction"])["SYMBOL"].nunique().unstack(fill_value=0).to_string())
    if write:
        conc.to_csv(config.TABLE_DIR / "step08_concordant_genes.tsv", sep="\t",
                    index=False, float_format="%.4g")
    go = run_go(conc, sorted(set(cl["SYMBOL"])), write=write)
    if not go.empty:
        show = go.groupby(["phase", "direction"]).head(3)
        print(show[["phase", "direction", "term", "overlap", "p_value", "q_BH"]]
              .to_string(index=False, float_format=lambda v: f"{v:.2g}"))
    plot_fig2(conc, go, expr)
    return conc, go
