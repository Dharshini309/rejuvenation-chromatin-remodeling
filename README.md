# Temporal Chromatin Remodeling and Persistent-Rejuvenation Gene Programs

BIOM/CIS/MTR 5350 final project repository. The work links a human transient-reprogramming/persistent-rejuvenation gene-selection framework to a mouse temporal H3K27me3 domain-remodeling analysis. These are complementary analyses and are kept explicitly separated where species or coordinate systems differ.

## Reproduce Fig 1A, Fig 1B and Fig 2 from raw GEO data

The whole story uses one system: the Chen et al. (2016) secondary OSKM reprogramming time course. The ChIP-seq (GSE67520) and the expression arrays (GSE67462) were made from the same days.

- **Fig 1A**: the fraction of H3K27me3 and H3K27ac domain boundaries that expand rather than contract between successive days. This gives the contraction → expansion → contraction phases.
- **Fig 1B**: whether genes whose promoters gain or lose H3K27me3 in a transition change expression in that same transition, compared with genes whose coverage does not change.
- **Fig 2**: the genes that follow the repressive rule in each phase. *Silenced* genes gained H3K27me3 and went down; *de-repressed* genes lost H3K27me3 and went up. Also their GO Biological Process enrichment.

Everything is rebuilt from public files by one Python pipeline. No processed tables from this repo are used.

**In a CoCalc terminal (or any Linux/macOS shell):**

```bash
git clone https://github.com/Dharshini309/rejuvenation-chromatin-remodeling.git
cd rejuvenation-chromatin-remodeling
pip install -r requirements.txt           # numpy, pandas, scipy, matplotlib (usually already installed)
python run_pipeline.py                     # ~3-6 min; downloads ~120 MB
```

Or open `notebooks/01_boundary_movement_pipeline.ipynb` and run the cells top to bottom. Use a Python 3 kernel.

| Step | Script | What it does | Main output |
|---|---|---|---|
| 1 | `pipeline/step01_download.py` | Downloads 18 peak BEDs (GSE67520; H3K27me3 GSM1648669–677, H3K27ac GSM1648651–659) from GEO, with an EBI mirror as fallback. Records each file's MD5 | `data/raw/GSE67520/`, `results/tables/step01_download_manifest.tsv` |
| 2 | `pipeline/step02_domains.py` | Merges peaks with gaps ≤ 25 kb into domains (= `bedtools merge -d 25000`), keeping chr1–19, X and Y | `data/processed/domains/*.bed`, `step02_domain_summary.tsv` |
| 3 | `pipeline/step03_boundaries.py` | Pairs left and right edges between adjacent days by reciprocal nearest neighbour, up to 250 kb apart. Moves of ±5 kb or less count as stationary; otherwise each edge is classed as expansion or contraction | `step03_boundary_movement_all_transitions.tsv` |
| 4 | `pipeline/step04_summarize_plot.py` | Computes expansion fraction, 95% Wilson CI, exact binomial test vs 0.5 and BH-adjusted q. Draws Fig 1 | `results/figures/Fig1_boundary_expansion_fraction.png/.pdf` |
| 5 | `pipeline/step05_sensitivity.py` | Re-runs the analysis over merge distances of 10/25/50 kb and stationary tolerances of ±2/5/10 kb | `results/figures/FigS1_sensitivity_H3K27me3.png` |
| 6 | `pipeline/step06_expression.py` | Downloads the GSE67462 series matrix and GPL6246 annotation and maps probes to genes. Runs a limma moderated t-test (`pipeline/limma_lite.py`) for each successive contrast. DEG = \|log2FC\| ≥ 1 and BH q < 0.05 | `step06_DE_successive_all_genes.tsv`, `step06_DEG_counts.tsv` |
| 7 | `pipeline/step07_promoter_k27_expression.py` | Classifies each gene's TSS (UCSC RefSeq) in each transition as gained, lost or unchanged H3K27me3 coverage, after an automatic mm9/mm10 build check. Compares log2FC between classes with Mann–Whitney and Fisher tests (BH) | `results/figures/Fig1B_*.png/.pdf`, `Fig1_combined.png/.pdf`, `step07_*.tsv` |
| 8 | `pipeline/step08_genes_GO.py` | Builds the silenced and de-repressed gene sets per phase. Runs GO BP over-representation (MGI GAF + go-basic.obo, hypergeometric, BH) | `results/figures/Fig2_concordant_genes_GO.png/.pdf`, `step08_*.tsv` |

If the GEO expression download or the probe-to-gene mapping fails, step 6 prints a warning and falls back to `GSE67462_gene_expression_FROZEN.tsv`, the replicate-level matrix committed to this repo. This is controlled by `EXPRESSION_SOURCE` in the config, and the source used is recorded in `results/tables/step06_expression_source.tsv`. All parameters live in `pipeline/config.py`. External sources: GEO (GSE67520, GSE67462, GPL6246), UCSC refGene (mm9/mm10) and the Gene Ontology Consortium (go-basic.obo, mgi.gaf). The GO release date is recorded in `results/tables/step08_GO_versions.tsv`. Unit tests with hand-checked answers run with `python -m pytest -q tests/`.

If the CoCalc project has no internet access, download the 18 `*_peaks.bed(.gz)` files from the GEO sample pages and upload them to `data/raw/GSE67520/`. Then run the same command: step 1 will validate the files instead of downloading them.

## Scientific questions

1. How does H3K27me3 domain-boundary architecture change over the Chen mouse reprogramming time course?
2. Do the early-contraction, intermediate-expansion, and late-contraction phases align with phase-associated transcriptional programs?
3. How do transiently induced and persistent youthward gene programs relate to the H3K27me3 interface-remodeling hypothesis?
4. Which Nair regulatory elements are linked to the 53-gene human persistent-rejuvenation subset?

## Repository layout

```text
.
├── README.md
├── analysis/
│   ├── rejuvenation_master_analysis.Rmd
│   └── supplementary/
│       ├── Chen_RNA_H3K27me3_boundary_expression_FIXED_v2.Rmd
│       └── Chen_H3K27me3_50kb_boundary_expression.Rmd
├── data/
│   ├── GSE67462_gene_expression_temporal_means.tsv
│   ├── DEG_union_any_step.csv
│   ├── H3K27me3_global_domain_summary.csv
│   ├── Nair_53_highconfidence.txt
│   ├── persistent_53_genes.csv
│   └── nair_regulatory_elements/
│       ├── Nair_53genes_all.txt
│       └── regulatory_peaks_53.txt
└── docs/
    ├── AI_implementation_plan.md
    ├── day10_age_reversal_choice.md
    └── reference_datasets.md
```

## Day 10 gene-selection rationale

Day 10 is the discovery/selection point used in the project-specific human OSKM analysis. The directional filtering sequence was 1,508 age-associated genes → 684 genes opposed to the iPSC direction → 136 Day 10 youthward/iPSC-opposed genes → 105 genes retained after the persistence criterion. A 53-gene subset was subsequently used for the Nair regulatory-element analysis.

Do not conflate this discovery point with the approximately Day 13 maturation-phase endpoint reported for specific outcomes in Gill et al. (2022). See [docs/day10_age_reversal_choice.md](docs/day10_age_reversal_choice.md) for the full interpretation.

## Data and provenance

The current data directory contains processed Chen expression, a processed DEG union, global H3K27me3 domain summaries, the 53-gene human persistent-rejuvenation set, and Nair regulatory-element subsets.

The processed reciprocal-matched H3K27me3 boundary-movement table is still in the project workspace and is not yet committed. Add it as `data/H3K27me3_boundary_movement_ALL_TRANSITIONS.tsv` to reproduce the boundary movement section. The full Nair source mapping file and the long DEG results table are also not mirrored here. See [data/README.md](data/README.md).

Public datasets and paper links are catalogued in [docs/reference_datasets.md](docs/reference_datasets.md). Primary source article: Gill et al., *Multi-omic rejuvenation of human cells by maturation phase transient reprogramming*, eLife 11:e71624 (2022), https://doi.org/10.7554/eLife.71624.

## Run the analysis

1. Clone or download this repository.
2. Open `analysis/rejuvenation_master_analysis.Rmd` from the repository root in RStudio.
3. Knit the notebook. It installs the required CRAN/Bioconductor packages where possible and writes results under `results/`.
4. The notebook uses the currently committed processed inputs. Boundary-movement calculations are conditional on the boundary table being present.

## Phase definitions

The current descriptive grouping is:
- **Early contraction:** d0→d1 and d1→d3
- **Intermediate expansion:** d3→d5, d5→d7 and d7→d11
- **Late contraction:** d11→d15 and d15→d18

These are project-defined groupings of adjacent transitions, not an independently estimated change-point model.

## Important limitations

- The boundary movement table contains processed reciprocal-matching results; raw ChIP-seq processing and boundary matching are not rerun in the master notebook.
- The DEG union is a processed input; the original limma model and filtering are not refit.
- The human 53-gene persistent-rejuvenation set/Nair coordinates and mouse Chen expression/chromatin data are species-distinct. Gene overlap does not establish coordinate compatibility.
- Nair confidence filtering is treated as upstream provenance; the notebook does not reconstruct the original filtering criterion.
- Temporal association and boundary proximity do not establish causal regulation.
- Do not commit passwords, access tokens, patient data, or other sensitive information.

## AI use documentation

See [docs/AI_implementation_plan.md](docs/AI_implementation_plan.md). 


