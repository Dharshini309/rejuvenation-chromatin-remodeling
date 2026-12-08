# Reference datasets and source papers

This project combines several related but non-identical analyses. Treat the accessions by their role; do not assume every dataset contributes to the same gene-selection stage.

| Accession / source | Role in the project | Species / assay |
|---|---|---|
| GSE113957 | Aging reference used to define youthward direction for age-associated genes | Human fibroblast bulk RNA-seq |
| GSE165177 | Gill OSKM discovery and post-withdrawal/recovery analysis | Human fibroblast expression |
| GSE297233 | Independent bulk OSK validation of the frozen gene coordinate | Human fibroblast bulk RNA-seq |
| GSE297234 | Independent temporal single-cell validation during OSKM | Human fibroblast scRNA-seq |
| GSE67462 | Chen temporal gene-expression series used for the mouse time-course component | Mouse expression array |
| GSE67520 | Chen mouse chromatin dataset associated with the temporal reprogramming analysis | Mouse chromatin |
| Nair regulatory-element atlas | Gene-linked regulatory-element annotations; the 53-gene subset is stored in `data/nair_regulatory_elements/` | Human regulatory elements |

## Primary paper for the Day 10 / transient-reprogramming discussion

Gill D, Parry A, Santos F, et al. (2022). **Multi-omic rejuvenation of human cells by maturation phase transient reprogramming.** eLife 11:e71624. DOI: https://doi.org/10.7554/eLife.71624

Official article: https://elifesciences.org/articles/71624

## Data retrieval

Use the linked NCBI GEO accession pages to retrieve original supplementary files and processed matrices. The repository stores the project-specific processed inputs used by the current workflows; it is not a mirror of all raw FASTQ, BAM, CEL, or supplementary GEO files.

## Coordinate and species restrictions

The human persistent-rejuvenation gene set and Nair regulatory elements are not directly coordinate-compatible with the mouse Chen H3K27me3 time course. Use gene orthology for gene-level comparisons and a documented genome-build conversion only when coordinate-level comparisons are scientifically justified.
