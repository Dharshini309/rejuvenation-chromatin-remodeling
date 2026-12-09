# Data directory

## Committed processed inputs

| File | Purpose | Notes |
|---|---|---|
| `GSE67462_gene_expression_temporal_means.tsv` | Chen mouse temporal expression means | Stage-level means; not replicate-level data for refitting limma |
| `DEG_union_any_step.csv` | Processed union of genes significant in at least one successive contrast | Contrast columns encode direction; `steps_Up` and `steps_Down` list contributing contrasts |
| `H3K27me3_global_domain_summary.csv` | Global H3K27me3 domain-property summary | Processed summary |
| `Nair_53_highconfidence.txt` | High-confidence Nair element-to-gene links | Existing processed subset for the persistent 53-gene list |
| `persistent_53_genes.csv` | Human persistent-rejuvenation gene set | Kept separate from mouse Chen gene-level analyses |

## Nair 53-gene subset files

- `nair_regulatory_elements/Nair_53genes_all.txt`: all available Nair gene-linked element associations filtered to the 53-gene set.
- `nair_regulatory_elements/regulatory_peaks_53.txt`: regulatory peak coordinates associated with the 53-gene subset.

## Project inputs not yet committed

The working project library includes a reciprocal-matched boundary movement file named `H3K27me3_boundary_movement_ALL_TRANSITIONS(2).tsv` (about 5.9 MB). The master notebook expects it at:

```text
data/H3K27me3_boundary_movement_ALL_TRANSITIONS.tsv
```

The original binary file could not be transferred from the private project file store through the available file export path in this session. The repository's master notebook therefore treats the boundary movement section as optional and skips it with a clear message when the table is absent. Add the source TSV at the path above to enable those calculations.

The project library also contains:
- `DEG_successive_all_results_long.csv` (about 23.9 MB): full successive-contrast statistics, including p-values and adjusted p-values.
- `Nair_peak_gene.txt` (about 77.8 MB): full Nair peak-to-gene source mapping.

These large source tables are not mirrored in this repository. The compact `DEG_union_any_step.csv` and the 53-gene Nair subsets are included so that the committed workflow can be inspected and the gene-set steps can be reproduced from the processed files. The full Nair mapping is not needed for the 53-gene subset analysis already represented here.

## Provenance and interpretation

See [../docs/reference_datasets.md](../docs/reference_datasets.md) and [../docs/day10_age_reversal_choice.md](../docs/day10_age_reversal_choice.md). The Day 10 human gene-selection analysis and the Chen mouse time course are not the same experiment.

Human persistent-rejuvenation genes/Nair annotations and mouse Chen expression/chromatin files must remain species-separated unless documented orthology and genome-build conversion are performed. Do not calculate cross-species genomic distances from raw coordinates.
