# H3K27me3 Domain Remodeling and Rejuvenation-Associated Gene Expression

BIOM/CIS/MTR 5350 final project. This repository contains an analysis workflow combining temporal mouse H3K27me3 domain-boundary movement, Chen mouse gene-expression results, phase-associated differential-expression gene sets, GO Biological Process enrichment, and a human persistent-rejuvenation reference set with Nair high-confidence regulatory-element annotations.

## Scientific question

Do temporal H3K27me3 domain-boundary dynamics during OSKM-mediated reprogramming coincide with phase-associated transcriptional programs, and how do the mouse findings relate to a human persistent-rejuvenation gene set and its Nair regulatory-element annotations?

## Repository layout

```text
.
├── README.md
├── analysis/
│   └── rejuvenation_master_analysis.Rmd
├── data/
│   ├── GSE67462_gene_expression_temporal_means.tsv
│   ├── DEG_union_any_step.csv
│   ├── H3K27me3_boundary_movement_ALL_TRANSITIONS.tsv
│   ├── H3K27me3_global_domain_summary.csv
│   ├── Nair_53_highconfidence.txt
│   └── persistent_53_genes.csv
├── docs/
│   └── AI_implementation_plan.md
└── results/
    ├── figures/
    └── tables/
```

## Input files and provenance

| File | Purpose | Source / provenance |
|---|---|---|
| `GSE67462_gene_expression_temporal_means.tsv` | Gene-level Chen mouse expression means at d0, d1, d3, d5, d7, d11, d15, d18 and iPSC | Processed expression derived from GEO GSE67462 |
| `DEG_union_any_step.csv` | 5,160 gene union of significant successive-transition DEGs, with direction by contrast | Existing processed project output; direction encoded in contrast columns and `steps_Up` / `steps_Down` |
| `H3K27me3_boundary_movement_ALL_TRANSITIONS.tsv` | Reciprocal-matched boundary observations across seven adjacent transitions | Existing processed H3K27me3 boundary analysis |
| `H3K27me3_global_domain_summary.csv` | Domain count, median domain size and genomic coverage by stage | Existing processed project output |
| `Nair_53_highconfidence.txt` | High-confidence Nair regulatory-element-to-gene associations for the human persistent-rejuvenation set | Existing processed Nair subset |
| `persistent_53_genes.csv` | Human 53-gene persistent-rejuvenation set and supporting metrics | Existing processed project output derived from the human rejuvenation analysis |

Public data accessions used in the project include Chen mouse expression GSE67462, Chen mouse chromatin data GSE67520, and Gill human transient-reprogramming expression GSE165177. Check the original papers and GEO metadata for full sample and processing details.

The full `Nair_peak_gene.txt` source table (about 78 MB) and raw FASTQ/BAM/CEL files are not included. The notebook uses the project-specific high-confidence Nair subset and processed inputs to keep the repository manageable. The full Nair source can be retrieved from the source publication/project archive; raw sequencing data can be obtained from GEO.

## Run the analysis

### RStudio

1. Clone or download this repository.
2. Open the repository as an RStudio Project or set the working directory to its root.
3. Open `analysis/rejuvenation_master_analysis.Rmd`.
4. Click **Knit**. The notebook installs missing CRAN/Bioconductor packages and writes outputs under `results/`.

### CoCalc

1. Clone or upload the repository into a CoCalc project.
2. Confirm the six input files are present in `data/`.
3. Open `analysis/rejuvenation_master_analysis.Rmd` and knit it using an R Markdown environment.
4. If package installation is unavailable in the compute environment, install the packages listed in the setup chunk and rerun.

## Phase definitions

The notebook uses the project's descriptive H3K27me3 grouping:

- Early contraction: d0→d1 and d1→d3
- Intermediate expansion: d3→d5, d5→d7 and d7→d11
- Late contraction: d11→d15 and d15→d18

These are groupings of adjacent transitions based on the observed boundary movement profile; they are not an independently estimated change-point model.

## Outputs

The master notebook writes boundary movement summaries and plots, temporal expression heatmap, phase-specific DEG tables, GO enrichment tables and figure, Nair high-confidence element counts, global H3K27me3 domain-property summaries, an input manifest and R session information to `results/figures/` and `results/tables/`.

## Important limitations

1. The boundary movement file contains processed reciprocal-matching results; the notebook does not rerun raw ChIP-seq processing or boundary matching.
2. The DEG union is a processed input; original limma model fitting and thresholds are not recalculated in this notebook.
3. GO enrichment is recalculated with the Chen expression matrix as the background universe. It may differ from prior GO output if the earlier analysis used different mapping or background settings.
4. Nair high-confidence associations are used as supplied; the original filtering threshold is not reconstructed.
5. The 53-gene persistent-rejuvenation reference and Nair annotations are human, while Chen expression/chromatin data are mouse. A documented ortholog mapping is required before formal cross-species overlap; this notebook does not make that mapping.
6. Temporal association or boundary proximity does not establish causal regulation.

## AI use documentation

The course specification requires documentation of AI use. See `docs/AI_implementation_plan.md`; include the relevant prompt/chat history export required by the instructor before final submission. Do not place passwords, tokens or other credentials in the repository.