# H3K27me3 domain dynamics and gene expression during OSKM reprogramming

**BIOM/CIS/MTR 5350 Final Project (2026)** · Dharshini Padmavathi Kannan

This repository is a reproducible analysis of one mouse reprogramming time course (Chen et al., 2016, *Cell Reports*). It asks three questions:

1. Do H3K27me3 (Polycomb) domain **boundaries** expand or contract between successive days of OSKM reprogramming? (**Fig 1A**)
2. When a gene's promoter **gains or loses** H3K27me3 coverage, does its expression change in the direction a repressive mark predicts, in the same transition? (**Fig 1B**)
3. Which genes follow that rule in each phase, and what biological processes do they share? (**Fig 2**)

The chromatin data (ChIP-seq, GSE67520) and the expression data (microarray, GSE67462) come from the **same cells at the same days**. This makes it possible to link them gene by gene.

---

## 1. Quick start: reproduce every figure

Run in a CoCalc terminal (or any Linux/macOS machine with Python ≥ 3.9 and internet access):

```bash
git clone https://github.com/Dharshini309/rejuvenation-chromatin-remodeling.git
cd rejuvenation-chromatin-remodeling
pip install -r requirements.txt        # numpy, pandas, scipy, matplotlib (usually already installed in CoCalc)
python run_pipeline.py                 # about 3–6 minutes; downloads about 120 MB of public data
```

When it finishes it prints `Done in … s`. All figures are in `results/figures/` and all tables in `results/tables/`.

**Running the notebook instead:** open `notebooks/01_boundary_movement_pipeline.ipynb` in CoCalc with a Python 3 kernel and choose **Kernel → Restart & Run All**. The cells run the same eight steps in order and show each output and figure as they go. The committed notebook already contains the outputs of a full CoCalc run.

**Optional unit tests** (they check the algorithms on small, hand-checkable examples; no internet needed):
```bash
python -m pytest -q tests/
```

> Notes for CoCalc
> * Use `pip install -r requirements.txt`, without `--user`. CoCalc runs Python inside a virtual environment, so `--user` fails there.
> * Cloning this public repository needs no password or GitHub account.
> * Downloaded raw data go to `data/raw/` and are re-used on later runs. Delete that folder to force a fresh download.

---

## 2. Repository layout: where to look

```text
rejuvenation-chromatin-remodeling/
├── README.md                     ← this file
├── run_pipeline.py               ← ONE command that runs steps 1–8 in order
├── requirements.txt
├── pipeline/                     ← the analysis code: one file per step, all commented
│   ├── config.py                 ← EVERY parameter, sample ID and download URL
│   ├── step01_download.py        ← download GEO peak files (+ MD5 manifest)
│   ├── step02_domains.py         ← merge peaks into 25-kb domains
│   ├── step03_boundaries.py      ← reciprocal nearest-edge matching, expansion/contraction calls
│   ├── step04_summarize_plot.py  ← expansion fraction, statistics, Fig 1A
│   ├── step05_sensitivity.py     ← robustness to parameters, Fig S1
│   ├── step06_expression.py      ← GSE67462 expression → successive-day DEGs
│   ├── limma_lite.py             ← limma moderated t-test (pure Python; checked against limma)
│   ├── step07_promoter_k27_expression.py ← promoter H3K27me3 gain/loss vs expression, Fig 1B
│   └── step08_genes_GO.py        ← concordant genes + GO enrichment, Fig 2
├── notebooks/
│   └── 01_boundary_movement_pipeline.ipynb ← same steps, cell by cell, with saved outputs
├── data/
│   ├── GSE67462_gene_expression_FROZEN.tsv ← gene × replicate expression matrix (see §4)
│   ├── raw/                      ← created by the pipeline (downloads; not committed)
│   └── processed/                ← created by the pipeline (domain BED files; not committed)
├── results/
│   ├── figures/                  ← Fig1A, Fig1B, Fig1_combined, Fig2, FigS1 (PNG + PDF)
│   └── tables/                   ← every intermediate and summary table (TSV)
├── report/
│   └── BIOM5350_final_project_writeup.docx ← the 3-page write-up
├── docs/
│   ├── AI_prompt_history.md      ← prompts given to the AI assistant and what it did
│   ├── AI_implementation_plan.md ← analysis plan, human decisions, verification
│   └── AI_session_2026-12-09_raw_data_pipeline.md ← technical log of the AI session
├── tests/test_pipeline.py        ← unit tests
└── legacy/                       ← earlier exploratory work, NOT used by the pipeline (see §6)
```

---

## 3. What each step does

| Step | Script | Input → output | Key method / parameter |
|---|---|---|---|
| 1 | `step01_download.py` | GEO GSE67520 → 18 peak BED files in `data/raw/GSE67520/` (MD5s in `results/tables/step01_download_manifest.tsv`) | H3K27me3 GSM1648669–677; H3K27ac GSM1648651–659 (d0, d1, d3, d5, d7, d11, d15, d18, iPSC) |
| 2 | `step02_domains.py` | peaks → domains (`data/processed/domains/`) | Peaks with gaps ≤ 25 kb are merged into one domain (= `bedtools merge -d 25000`); chr1–19, X, Y only |
| 3 | `step03_boundaries.py` | domains → matched boundary pairs (`step03_boundary_movement_all_transitions.tsv`) | Left and right edges are matched separately by reciprocal nearest neighbour, ≤ 250 kb apart. A move of ≤ 5 kb is stationary; otherwise the edge expands or contracts |
| 4 | `step04_summarize_plot.py` | → **Fig 1A**, `step04_expansion_fraction_summary.tsv` | Expansion fraction = expanding / (expanding + contracting); exact binomial test vs 0.5; BH correction; 95% Wilson CI |
| 5 | `step05_sensitivity.py` | → **Fig S1** | Repeats steps 2–4 with merge distances of 10/25/50 kb and stationary tolerances of ±2/5/10 kb |
| 6 | `step06_expression.py` | expression → `step06_DE_successive_all_genes.tsv`, `step06_DEG_counts.tsv` | Moderated t-test (limma eBayes) for d1 vs d0, d3 vs d1, …, iPSC vs d18. DEG = \|log2FC\| ≥ 1 and BH q < 0.05 |
| 7 | `step07_promoter_k27_expression.py` | domains + DE → **Fig 1B**, **Fig1_combined**, `step07_*.tsv` | One TSS per gene (UCSC RefSeq). The genome build is checked automatically and **mm9** is selected. Each promoter is classed as Gained / Lost / No change in H3K27me3 coverage. Tests: Mann–Whitney (log2FC) and Fisher (concordant DEGs), with BH correction |
| 8 | `step08_genes_GO.py` | → **Fig 2**, `step08_concordant_genes.tsv`, `step08_GO_BP_enrichment.tsv` | *Silenced* = gained H3K27me3 and DEG down; *de-repressed* = lost H3K27me3 and DEG up. GO Biological Process enrichment: hypergeometric test, BH, terms of 10–500 genes; MGI annotations propagated up the GO graph |

To change a parameter, edit `pipeline/config.py` and re-run `python run_pipeline.py`. Every output is regenerated.

---

## 4. Data sources

| Data | Accession / source | Used for |
|---|---|---|
| ChIP-seq peak calls, H3K27me3 and H3K27ac, MEF d0 → iPSC | GEO **GSE67520** (Chen et al. 2016), downloaded automatically | Fig 1A, Fig 1B, Fig 2 |
| Expression microarray, same time course, 2 replicates per state | GEO **GSE67462**, Affymetrix Mouse Gene 1.0 ST (GPL6246) | Fig 1B, Fig 2 |
| Gene TSS coordinates | UCSC refGene mm9 (mm10 is downloaded only for the build check) | Fig 1B, Fig 2 |
| Gene Ontology | geneontology.org `go-basic.obo` + `mgi.gaf` (the release date is written to `step08_GO_versions.tsv`) | Fig 2 |

**About the expression matrix.** GEO processed GSE67462 with a RefSeq-based custom CDF, so its probe IDs are RefSeq accessions such as `NM_001001130.2_at`, not standard GPL6246 IDs.

The report uses `data/GSE67462_gene_expression_FROZEN.tsv`. This is the gene × replicate log2 matrix (20,446 genes × 18 arrays) derived from that series matrix during earlier work, and `EXPRESSION_SOURCE = "frozen"` in `config.py` selects it.

To rebuild the matrix directly from GEO instead, set `EXPRESSION_SOURCE = "geo"`. The pipeline then maps each RefSeq accession to its gene symbol through UCSC refGene. Gene-level values can differ slightly from the frozen matrix, depending on how multiple probes per gene are collapsed, so DEG counts may shift a little.

We used the authors' processed peak calls rather than re-aligning raw reads. Processing 18 ChIP-seq libraries from FASTQ would exceed the 50 GB CoCalc storage limit, and the question concerns domain geometry, which the peak calls capture.

---

## 5. Main results (from the committed CoCalc run)

* **Fig 1A: H3K27me3 boundaries contract, then expand, then contract.**
  * The expansion fraction was 34.9% (d0→d1), 38.9% (d1→d3), 55.9% (d3→d5), 62.1% (d5→d7), 65.2% (d7→d11), 30.0% (d11→d15) and 24.7% (d15→d18).
  * Every transition differs from 50% (BH q < 0.001).
  * H3K27ac moves largely opposite to H3K27me3: it is contraction-biased during d1–d11 and expansion-biased at d11→d15 (72.5%).
* **Fig 1B: promoter H3K27me3 changes track expression in the predicted direction.**
  * In early contraction, intermediate expansion and late contraction alike, genes whose promoter **gained** H3K27me3 had lower log2FC than unchanged genes (q ≤ 1e-10), and genes that **lost** it had higher log2FC (q ≤ 1e-9).
  * Gained genes were 2.8–5.5× more often significantly down-regulated than unchanged genes.
* **Fig 2: phase-specific gene programs.**
  * Early silenced genes are enriched for extracellular-matrix organisation (e.g. *Lox*, *Loxl1*, *Loxl2*; q = 3.6e-4).
  * Intermediate-expansion silenced genes are enriched for integrin-mediated adhesion and axon guidance (*Snai2*, *Serpine1*, *Nrp1*; q ≤ 5e-3).
  * Late de-repressed genes are enriched for angiogenesis and wound-healing regulation (q = 0.018).
  * The full tables are in `results/tables/`.

---

## 6. `legacy/`: earlier work, kept for transparency

`legacy/` holds the exploratory R notebooks, processed tables and draft documents from before this pipeline existed. This includes an earlier attempt to relate human Nair et al. regulatory elements and a human persistent-rejuvenation gene set to the mouse boundaries.

That cross-species comparison was **dropped**. Human element coordinates cannot be compared with mouse boundary coordinates without orthology and liftOver, so the final analysis uses only the Chen mouse data. Nothing in `legacy/` is read by `run_pipeline.py`.

---

## 7. AI use

An AI assistant (Claude, Anthropic) helped write and debug the pipeline. The scientific decisions, the CoCalc runs and the interpretation were made and checked by the student. See `docs/AI_prompt_history.md` for the prompts and `docs/AI_implementation_plan.md` for the plan, the human decisions and the verification steps.

## References

* Chen J, et al. (2016) Hierarchical Oct4 binding in concert with primed epigenetic rearrangements during somatic cell reprogramming. *Cell Reports* 14:1540–1554. doi:10.1016/j.celrep.2016.01.013
* Smyth GK (2004) Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Stat Appl Genet Mol Biol* 3:3.
* Gene Ontology Consortium (2023) The Gene Ontology knowledgebase in 2023. *Genetics* 224:iyad031.
