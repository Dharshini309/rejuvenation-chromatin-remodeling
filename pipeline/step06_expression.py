"""
Step 6 - Chen RNA (GSE67462): from the GEO series matrix to differential
expression between successive reprogramming states.

GSE67462 profiles the SAME secondary-reprogramming system and time points as
the ChIP-seq in GSE67520 (MEF d0 -> d1, d3, d5, d7, d11, d15, d18 -> iPSC),
two biological replicates per state, on Affymetrix Mouse Gene 1.0 ST arrays
(GPL6246). The series matrix holds the submitters' normalised log2 values.

Workflow
  1. download the series matrix and the GPL6246 probe annotation
  2. assign every sample to its state from the GEO sample title/characteristics
  3. probes -> genes: drop probes without exactly one gene symbol; when several
     probes measure one gene keep the probe with the highest mean expression
  4. limma-style moderated t-test (pipeline/limma_lite.py) for each successive
     contrast (d1 vs d0, d3 vs d1, ..., iPSC vs d18), BH within contrast
  5. DEG = |log2FC| >= 1 and BH q < 0.05 (config.DEG_LOG2FC / DEG_FDR)

Outputs
  results/tables/step06_sample_map.tsv
  results/tables/step06_gene_expression_log2.tsv        (genes x 18 samples)
  results/tables/step06_DE_successive_all_genes.tsv      (every gene, every contrast)
  results/tables/step06_DEG_counts.tsv
"""

import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import config
from pipeline.step01_download import fetch_any
from pipeline.limma_lite import moderated_contrasts

STATES = config.TIMEPOINTS  # d0 ... d18, iPSC
CONTRASTS = {f"{b}_vs_{a}": (b, a) for a, b in zip(STATES[:-1], STATES[1:])}


# --------------------------------------------------------------------------
# Reading GEO files
# --------------------------------------------------------------------------
def _open(path: Path):
    return gzip.open(path, "rt", errors="replace") if path.suffix == ".gz" \
        else open(path, "rt", errors="replace")


def read_series_matrix(path: Path):
    """Return (expression DataFrame probes x GSM, sample metadata DataFrame)."""
    meta, rows, in_table = {}, [], False
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                rows.append([x.strip('"') for x in line.split("\t")])
            elif line.startswith("!Sample_"):
                key, *vals = line.split("\t")
                vals = [v.strip('"') for v in vals]
                # characteristics can repeat: keep them all, joined
                meta[key] = [f"{meta[key][i]}; {v}" for i, v in enumerate(vals)] \
                    if key in meta else vals
    header, body = rows[0], rows[1:]
    expr = pd.DataFrame(body, columns=header).set_index("ID_REF")
    expr = expr.apply(pd.to_numeric, errors="coerce")
    meta = pd.DataFrame(meta)
    meta.columns = [c.replace("!Sample_", "") for c in meta.columns]
    return expr, meta


def read_platform_symbols(path: Path) -> pd.Series:
    """probe ID -> gene symbol from a GEO .annot or family .soft file."""
    lines, in_table = [], False
    with _open(path) as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table:
                lines.append(line.rstrip("\n").split("\t"))
    tab = pd.DataFrame(lines[1:], columns=lines[0])
    if "Gene symbol" in tab.columns:            # .annot format
        sym = tab["Gene symbol"]
    elif "gene_assignment" in tab.columns:       # .soft: "NM_x // Sym // desc // ..."
        sym = tab["gene_assignment"].str.split(" /// ").str[0].str.split(" // ").str[1]
        # several distinct symbols in one assignment -> ambiguous probe
        multi = tab["gene_assignment"].fillna("").apply(
            lambda s: len({p.split(" // ")[1] for p in s.split(" /// ") if " // " in p}) > 1)
        sym = sym.where(~multi)
    else:
        raise ValueError(f"No gene-symbol column found in {path.name}")
    sym.index = tab["ID"].astype(str)
    sym = sym.replace({"": np.nan, "---": np.nan})
    return sym[sym.notna() & ~sym.astype(str).str.contains("///")]


def assign_states(meta: pd.DataFrame) -> pd.DataFrame:
    """Map each GSM to a state (d0..d18, iPSC) and a replicate number."""
    fields = [c for c in meta.columns if re.match(r"(title|source_name|characteristics)", c)]
    # "(?!\d)" rather than "\b": in GEO titles such as
    # "Reprogramming_cells_at_day3_rep1" the number is followed by "_",
    # which counts as a word character, so "\b" would never match.
    day_re = re.compile(r"(?:day|(?<![a-z])d)[ _-]?0*(\d+)(?!\d)", re.I)
    ips_re = re.compile(r"(?<![a-z])ips", re.I)
    mef_re = re.compile(r"(?<![a-z])mefs?(?![a-z])|embryonic fibroblast", re.I)  # day 0 = starting MEFs
    out = []
    for _, row in meta.iterrows():
        gsm, state = row["geo_accession"], config.GSE67462_SAMPLE_MAP.get(row["geo_accession"])
        # Title first, then other fields; a day number wins over the word "iPS"
        # (a late time point may be described as "dox-independent iPS-like").
        for f in fields:
            if state:
                break
            txt = str(row[f])
            m = day_re.search(txt)
            if m:
                state = f"d{int(m.group(1))}"
            elif ips_re.search(txt):
                state = "iPSC"
            elif mef_re.search(txt):
                state = "d0"
        out.append(dict(gsm=gsm, state=state,
                        description=" | ".join(str(row[f]) for f in fields)[:120]))
    smap = pd.DataFrame(out)
    bad = smap[~smap["state"].isin(STATES)]
    counts = smap["state"].value_counts()
    if len(bad) or set(counts.index) != set(STATES):
        print(smap.to_string(index=False))
        raise ValueError("Could not assign every GEO sample to d0..d18/iPSC. "
                         "Fill config.GSE67462_SAMPLE_MAP = {GSM: state} and re-run.")
    # replicate number from the title if stated ("rep2", "replicate 2"), else by order
    rep = smap["description"].str.extract(r"rep(?:licate)?[ _-]?(\d+)", flags=re.I)[0]
    smap["replicate"] = pd.to_numeric(rep, errors="coerce")
    if smap["replicate"].isna().any() or smap.duplicated(["state", "replicate"]).any():
        smap["replicate"] = smap.groupby("state").cumcount() + 1
    smap["replicate"] = smap["replicate"].astype(int)
    smap["state"] = pd.Categorical(smap["state"], STATES, ordered=True)
    return smap.sort_values(["state", "replicate"]).reset_index(drop=True)


def refseq_probe_symbols(probe_ids) -> pd.Series:
    """
    probe ID "NM_001001130.2_at" -> gene symbol via UCSC refGene (mm10):
    strip "_at" and the version suffix, then look the accession up in
    refGene's name -> name2 columns. Accessions with >1 symbol are dropped.
    """
    path = config.ANNOT_DIR / "refGene_mm10.txt.gz"
    fetch_any(config.REFGENE_URLS["mm10"], path)
    rg = pd.read_csv(path, sep="\t", header=None, usecols=[1, 12], names=["acc", "symbol"])
    rg = rg.drop_duplicates()
    ok = rg.groupby("acc")["symbol"].nunique() == 1
    acc2sym = rg[rg["acc"].isin(ok[ok].index)].drop_duplicates("acc").set_index("acc")["symbol"]
    ids = pd.Index(probe_ids).astype(str)
    acc = ids.str.replace(r"_at$", "", regex=True).str.replace(r"\.\d+$", "", regex=True)
    sym = pd.Series(acc.map(acc2sym).to_numpy(), index=ids)
    return sym.dropna()


# --------------------------------------------------------------------------
def collapse_to_genes(expr: pd.DataFrame, symbols: pd.Series) -> pd.DataFrame:
    """Keep, for each gene, the probe with the highest mean log2 expression."""
    expr = expr.copy()
    expr.index = expr.index.astype(str).str.strip()
    symbols = symbols.copy()
    symbols.index = symbols.index.astype(str).str.strip()
    symbols = symbols[~symbols.index.duplicated()]
    expr = expr.loc[expr.index.isin(symbols.index)]
    expr["SYMBOL"] = symbols.loc[expr.index].values
    expr["_mean"] = expr.drop(columns="SYMBOL").mean(axis=1)
    best = expr.sort_values("_mean", ascending=False).drop_duplicates("SYMBOL")
    return best.drop(columns="_mean").set_index("SYMBOL").sort_index()


def genes_from_geo():
    """Primary route: GEO series matrix + GPL6246 annotation -> genes x samples."""
    sm_path = fetch_any(config.SERIES_MATRIX_URLS, config.EXPR_DIR / "GSE67462_series_matrix.txt.gz")
    annot_path = None
    for url in config.PLATFORM_ANNOT_URLS:     # annot file preferred, soft as fallback
        dest = config.ANNOT_DIR / url.rsplit("/", 1)[1]
        try:
            fetch_any([url], dest)
            annot_path = dest
            break
        except RuntimeError as exc:
            print(f"  (platform file not available: {exc.args[0].splitlines()[0]})")
    if annot_path is None:
        raise RuntimeError("No GPL6246 annotation could be downloaded.")

    expr, meta = read_series_matrix(config.EXPR_DIR / "GSE67462_series_matrix.txt.gz")
    smap = assign_states(meta)
    print("  sample -> state assignment (check this against GEO):")
    print(smap[["gsm", "state", "replicate", "description"]].to_string(index=False))

    if expr.max().max() > 50:                  # safety: values must be log2
        print("  values look linear-scale -> applying log2(x + 1)")
        expr = np.log2(expr + 1)

    # --- diagnostics so a mapping problem is visible immediately
    print(f"  series matrix: {expr.shape[0]:,} probes x {expr.shape[1]} samples; "
          f"first probe IDs: {expr.index[:3].tolist()}; "
          f"non-missing values: {int(expr.notna().sum().sum()):,}")
    if expr.shape[0] == 0 or expr.notna().sum().sum() == 0:
        raise RuntimeError("The GEO series matrix contains no expression values.")
    symbols = read_platform_symbols(annot_path)
    if expr.index.astype(str).str.match(r"^[NX][MR]_\d+(\.\d+)?_at$").mean() > 0.5:
        # Custom RefSeq CDF (e.g. "NM_001001130.2_at"): map accession -> symbol
        symbols = refseq_probe_symbols(expr.index)
        annot_path = Path("refGene_mm10.txt.gz (RefSeq accession -> symbol)")
    print(f"  platform file {annot_path.name}: {len(symbols):,} probes with one gene symbol; "
          f"first IDs: {symbols.index[:3].tolist()} -> {symbols.iloc[:3].tolist()}")
    overlap = expr.index.astype(str).str.strip().isin(symbols.index.str.strip()).sum()
    print(f"  probes found in both files: {overlap:,}")
    if overlap == 0:
        raise RuntimeError("No probe IDs are shared between the series matrix and the platform "
                           "annotation - see the example IDs printed above.")

    genes = collapse_to_genes(expr, symbols)
    genes = genes[smap["gsm"]]                # columns ordered d0 rep1, d0 rep2, ...
    genes.columns = [f"{s}_rep{r}" for s, r in zip(smap["state"], smap["replicate"])]
    n_before = len(genes)
    genes = genes.dropna()
    print(f"  {len(expr):,} probes -> {n_before:,} genes ({n_before - len(genes):,} dropped for "
          f"missing values) -> {len(genes):,} genes analysed")
    if len(genes) < 1000:
        raise RuntimeError("Fewer than 1,000 genes left after probe-to-gene mapping.")
    return genes, smap


def genes_from_frozen():
    """
    Fallback route: the replicate-level gene matrix committed to this repository
    (GSE67462_gene_expression_FROZEN.tsv: SYMBOL + d0_rep1 ... iPSC_rep2), which was
    derived earlier from the same GEO series. Used only if the GEO route fails;
    the run then says so loudly and records it in step06_expression_source.tsv.
    """
    for path in config.FROZEN_EXPRESSION_CANDIDATES:
        if path.exists():
            g = pd.read_csv(path, sep="\t")
            g = g.dropna(subset=["SYMBOL"]).drop_duplicates("SYMBOL").set_index("SYMBOL")
            cols = [f"{s}_rep{r}" for s in STATES for r in (1, 2)]
            missing = set(cols) - set(g.columns)
            if missing:
                raise RuntimeError(f"{path} lacks columns {sorted(missing)}")
            g = g[cols].apply(pd.to_numeric, errors="coerce").dropna()
            smap = pd.DataFrame({"gsm": [config.FROZEN_GSM[c] for c in cols],
                                 "state": [c.split("_rep")[0] for c in cols],
                                 "replicate": [int(c.split("_rep")[1]) for c in cols],
                                 "description": f"from {path.name}"})
            print(f"  using {path} ({len(g):,} genes)")
            return g, smap
    raise RuntimeError("Frozen expression file not found in: "
                       + ", ".join(str(p) for p in config.FROZEN_EXPRESSION_CANDIDATES))


def run_expression(write: bool = True):
    source = config.EXPRESSION_SOURCE
    genes = None
    if source == "frozen":
        print("  expression source set to 'frozen' in config (the matrix used for the report)")
    if source in ("auto", "geo"):
        try:
            genes, smap = genes_from_geo()
            source = "GEO series matrix (GSE67462), probes mapped to genes"
        except Exception as exc:
            if config.EXPRESSION_SOURCE == "geo":
                raise
            print("\n  !!! GEO expression route failed:", str(exc).splitlines()[0])
            print("  !!! Falling back to the repository's frozen GSE67462 gene matrix.\n")
    if genes is None:
        genes, smap = genes_from_frozen()
        source = ("data/GSE67462_gene_expression_FROZEN.tsv"
                  + (" (fallback after GEO route failed)" if config.EXPRESSION_SOURCE != "frozen" else ""))
    print(f"  expression source: {source}")

    de = moderated_contrasts(genes, [c.split("_rep")[0] for c in genes.columns], CONTRASTS)
    de["DEG"] = np.where((de["adj.P.Val"] < config.DEG_FDR) & (de["logFC"] >= config.DEG_LOG2FC), "up",
                np.where((de["adj.P.Val"] < config.DEG_FDR) & (de["logFC"] <= -config.DEG_LOG2FC),
                         "down", "ns"))
    counts = (de.groupby(["contrast", "DEG"], sort=False).size().unstack(fill_value=0)
              .reindex(columns=["up", "down"], fill_value=0))
    counts["total"] = counts.sum(axis=1)
    print(f"  limma prior df = {de.attrs['prior_df']:.2f}; DEGs per contrast:")
    print(counts.to_string())

    if write:
        config.TABLE_DIR.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([dict(expression_source=source, n_genes=len(genes))]).to_csv(
            config.TABLE_DIR / "step06_expression_source.tsv", sep="\t", index=False)
        smap.to_csv(config.TABLE_DIR / "step06_sample_map.tsv", sep="\t", index=False)
        genes.to_csv(config.TABLE_DIR / "step06_gene_expression_log2.tsv", sep="\t", float_format="%.4f")
        de.to_csv(config.TABLE_DIR / "step06_DE_successive_all_genes.tsv", sep="\t",
                  index=False, float_format="%.6g")
        counts.to_csv(config.TABLE_DIR / "step06_DEG_counts.tsv", sep="\t")
    return genes, de


if __name__ == "__main__":
    run_expression()
