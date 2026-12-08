# Project asset inventory and transfer notes

Checked against the saved `rejuvenation` project library and the public GitHub repository on 2026-12-08.

## Added to GitHub in this update

- `analysis/supplementary/Chen_RNA_H3K27me3_boundary_expression_FIXED_v2.Rmd`
- `analysis/supplementary/Chen_H3K27me3_50kb_boundary_expression.Rmd`
- `docs/AI_implementation_plan.md`
- `docs/day10_age_reversal_choice.md`
- `docs/persistent_rejuvenation_pedagogical_slides_summary.md`
- `docs/reference_datasets.md`
- `docs/BIOM5350_final_project_writeup_draft_text_companion.md`
- `docs/rejuvenation_workflow_text_companion.md`
- `docs/project_asset_inventory.md`
- `data/nair_regulatory_elements/Nair_53genes_all.txt`
- `data/nair_regulatory_elements/regulatory_peaks_53.txt`

The master R Markdown notebook was updated so it can run the committed expression/DEG/Nair analyses without the boundary-movement TSV. It will skip the boundary-movement section until that file is supplied. Output folders for figures and tables are present.

## Already present in the repository before this update

- Chen temporal expression means (`GSE67462_gene_expression_temporal_means.tsv`)
- Processed DEG union (`DEG_union_any_step.csv`)
- Global H3K27me3 domain summary (`H3K27me3_global_domain_summary.csv`)
- Human persistent 53-gene set (`persistent_53_genes.csv`)
- Nair high-confidence 53-gene regulatory-element table (`Nair_53_highconfidence.txt`)
- Master R Markdown notebook and root README

## Original files found but not binary-uploaded

- `persistent_rejuvenation_pedagogical_slides (10).pdf`
- `persistent_rejuvenation_analysis (12).pdf`
- `BIOM5350_Three_Page_Final_Project_Writeup_DRAFT.pdf`
- `BIOM5350_Three_Page_Final_Project_Writeup_DRAFT.docx`
- `Rejuvenation workflow.docx`
- `H3K27me3_global_domain_analysis(1).pdf`
- `Chen H3K27me3 domains: n, avgR, L (d0 to iPSC).pdf`

The private project file store did not expose an authorized raw-byte export path for these originals during this session. Text companions were created for the final-project writeup and workflow notes, and a searchable summary was added for the pedagogical slide deck. These companions do not reproduce the original formatting or embedded figures.

## Larger source inputs not mirrored

- `H3K27me3_boundary_movement_ALL_TRANSITIONS(2).tsv` (about 5.9 MB)
- `DEG_successive_all_results_long.csv` (about 23.9 MB)
- `Nair_peak_gene.txt` (about 77.8 MB)

The boundary-movement file is the immediate missing input for reproducing the full chromatin-boundary section. The master notebook currently skips those summaries if the input is unavailable. Add it as `data/H3K27me3_boundary_movement_ALL_TRANSITIONS.tsv`.

## Copyrighted source paper

The eLife article PDF is not re-hosted in the public repository. Use the official article and DOI links in `docs/reference_datasets.md`. The repository contains project analysis notes, not a mirror of the journal publication.
