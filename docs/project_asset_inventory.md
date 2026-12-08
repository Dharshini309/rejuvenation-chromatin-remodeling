# Project asset inventory and transfer notes

Checked against the saved `rejuvenation` project library and the public GitHub repository on 2026-12-08.

## Added to GitHub in this update

- `analysis/supplementary/Chen_RNA_H3K27me3_boundary_expression_FIXED_v2.Rmd`
- `analysis/supplementary/Chen_H3K27me3_50kb_boundary_expression.Rmd`
- `docs/AI_implementation_plan.md`
- `docs/day10_age_reversal_choice.md`
- `docs/reference_datasets.md`
- `data/nair_regulatory_elements/Nair_53genes_all.txt`
- `data/nair_regulatory_elements/regulatory_peaks_53.txt`

The main analysis notebook was updated so that it runs without the boundary-movement TSV and skips that optional section until the table is added. The README was revised to describe the Day 10 gene-selection logic and the distinction between human persistent-rejuvenation and mouse Chen analyses.

## Already present in the repository before this update

- Chen temporal expression means (`GSE67462_gene_expression_temporal_means.tsv`)
- Processed DEG union (`DEG_union_any_step.csv`)
- Global H3K27me3 domain summary (`H3K27me3_global_domain_summary.csv`)
- Human persistent 53-gene set (`persistent_53_genes.csv`)
- Nair high-confidence 53-gene regulatory-element table (`Nair_53_highconfidence.txt`)
- Master R Markdown notebook and root README

## Files found in the project library but not binary-uploaded

- `persistent_rejuvenation_pedagogical_slides (10).pdf`
- `persistent_rejuvenation_analysis (12).pdf`
- `BIOM5350_Three_Page_Final_Project_Writeup_DRAFT.pdf`
- `BIOM5350_Three_Page_Final_Project_Writeup_DRAFT.docx`
- `Rejuvenation workflow.docx`
- `H3K27me3_global_domain_analysis(1).pdf`
- `Chen H3K27me3 domains: n, avgR, L (d0 to iPSC).pdf`

The private project file store did not expose an authorized raw-byte export for these files during this session. They are therefore not represented as uploaded binaries, and no claim is made that they are in GitHub. Their contents informed the project documentation where the indexed text was available.

## Larger source inputs not mirrored

- `H3K27me3_boundary_movement_ALL_TRANSITIONS(2).tsv` (about 5.9 MB)
- `DEG_successive_all_results_long.csv` (about 23.9 MB)
- `Nair_peak_gene.txt` (about 77.8 MB)

The boundary-movement file is the immediate missing input for reproducing the full chromatin-boundary section. The master notebook currently skips those summaries if the input is unavailable. Add it as `data/H3K27me3_boundary_movement_ALL_TRANSITIONS.tsv`.

## Copyrighted source paper

The eLife article PDF is not re-hosted in the public repository. Use the official article and DOI links in `docs/reference_datasets.md`. The repository contains the project's own analysis notes, not a mirror of the journal publication.
