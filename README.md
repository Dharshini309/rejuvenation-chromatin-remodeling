# Temporal Chromatin Remodeling and Persistent-Rejuvenation Gene Programs

BIOM/CIS/MTR 5350 final project repository. The work links a human transient-reprogramming/persistent-rejuvenation gene-selection framework to a mouse temporal H3K27me3 domain-remodeling analysis. These are complementary analyses and are kept explicitly separated where species or coordinate systems differ.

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

See [docs/AI_implementation_plan.md](docs/AI_implementation_plan.md). Add any required prompt/chat-history export according to the course instructions before submission.

## Project notes and handoff documents

- [Day 10 age-reversal selection rationale](docs/day10_age_reversal_choice.md)
- [Persistent-rejuvenation pedagogical slide summary](docs/persistent_rejuvenation_pedagogical_slides_summary.md)
- [Final-project writeup draft — text companion](docs/BIOM5350_final_project_writeup_draft_text_companion.md)
- [Broader rejuvenation workflow — text companion](docs/rejuvenation_workflow_text_companion.md)
- [Reference datasets and source-paper links](docs/reference_datasets.md)
- [Uploaded asset inventory and remaining gaps](docs/project_asset_inventory.md)
