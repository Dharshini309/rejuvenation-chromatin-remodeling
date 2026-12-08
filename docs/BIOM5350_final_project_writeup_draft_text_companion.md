# Temporal Chromatin-Domain Remodeling and Transcriptional Programs During OSKM Reprogramming

**BIOM/CIS/MTR 5350 Final Project — draft for review**  
**Text companion converted from the project DOCX on 2026-12-08.** The original DOCX and its embedded visual elements are not included in this GitHub repository; this Markdown companion preserves the extracted text.

## Introduction and rationale

Transient expression of OCT4, SOX2, KLF4 and c-MYC (OSKM) can move somatic cells toward a younger molecular state, whereas prolonged reprogramming risks loss of somatic identity and progression toward pluripotency. A key question is how chromatin remodeling unfolds over time and whether the transcriptional programs associated with these changes are related to genes that retain rejuvenation-associated expression after OSKM withdrawal.

H3K27me3 is associated with Polycomb-mediated repressive chromatin, whereas H3K27ac is associated with active regulatory chromatin. Their domain boundaries may move in different ways over a reprogramming time course; therefore, this project quantifies each mark independently rather than assuming that they must move in opposite directions.

The project combines temporal mouse chromatin and expression data with a human persistent-rejuvenation gene set and a regulatory-element-to-gene atlas. The mouse datasets provide a time-resolved framework; the human analysis provides 53 genes previously selected for persistent rejuvenation-associated behavior after transient reprogramming.

## Central question and hypothesis

**Question:** Do temporal H3K27me3 and H3K27ac domain-boundary dynamics during OSKM reprogramming align with phase-specific gene-expression programs, and are regulatory elements associated with persistent human rejuvenation genes located near these moving boundaries?

**Hypothesis:** The early contraction, intermediate expansion and late contraction regimes of H3K27me3 boundaries are associated with distinct transcriptional and biological-process signatures. A subset of regulatory elements linked to persistent human rejuvenation genes will lie near boundaries that move during particular intervals. These are predicted associations, not evidence that boundary movement causes expression changes.

## Specific objectives

- Quantify temporal H3K27me3 and H3K27ac domain-boundary movement across the mouse OSKM time course.
- Identify phase-associated differentially expressed genes (DEGs) and enriched Gene Ontology (GO) biological processes.
- Relate Nair regulatory-element annotations to the 53-gene human persistent-rejuvenation set and identify elements near moving boundaries.
- Prioritize candidate genes for cross-species ortholog mapping and integrated interpretation.

## Datasets

Chen et al.: GSE67520 (mouse temporal H3K27me3/H3K27ac ChIP-seq) and GSE67462 (mouse Affymetrix expression array; 18 samples, two replicates per state, d0–d18 plus iPSC). Gill et al.: GSE165177 human transient-reprogramming expression data, used in the prior derivation of the 53-gene persistent-rejuvenation set. Nair et al. (2023): regulatory-element-to-gene associations with accessibility and expression metrics.

## Methods and preliminary results

### Chromatin-domain definition and boundary tracking

Processed broad-peak intervals for H3K27me3 and H3K27ac were organized into domains using a 25-kb inter-peak merging distance. For each adjacent pair (d0→d1, d1→d3, d3→d5, d5→d7, d7→d11, d11→d15 and d15→d18), left and right edges were tracked separately. Edges were matched on chromosome and orientation by reciprocal nearest-neighbor matching (maximum distance 250 kb). Displacements within ±5 kb were stationary; larger movements were classified as expansion or contraction using edge orientation and genomic-coordinate direction.

Expansion fraction was calculated among non-stationary matched boundaries. H3K27me3 showed an early contraction-biased interval (d0–d3), an expansion-biased interval (d3–d11), and a late contraction-biased interval (d11–d18). H3K27ac was analyzed in parallel without assuming it mirrored H3K27me3.

### Boundary-movement summary

| Transition | H3K27me3 expansion | H3K27ac expansion |
|---|---:|---:|
| d0→d1 | 34.9% | 49.2% |
| d1→d3 | 38.9% | 72.3% |
| d3→d5 | 55.9% | 53.1% |
| d5→d7 | 62.1% | 65.3% |
| d7→d11 | 65.2% | 64.8% |
| d11→d15 | 30.0% | 27.5% |
| d15→d18 | 24.7% | 58.0% |

### Expression analysis and phase-associated DEGs

The Chen GSE67462 expression matrix contains two biological replicates for each of nine states (d0, d1, d3, d5, d7, d11, d15, d18 and iPSC). PCA showed stage-associated separation; PC1 and PC2 explained 37.8% and 33.2% of variance, respectively. Successive time-point contrasts were filtered using |log2 fold change| ≥ 1 and Benjamini–Hochberg adjusted P < 0.05. The phase-level sets are unions of significant genes across contrasts within each H3K27me3 regime.

The seven contrasts contained 3,006, 642, 265, 220, 636, 411 and 1,894 DEGs, respectively. Phase-level unions contained 3,374 unique genes during early contraction, 909 during intermediate expansion and 2,081 during late contraction. Some genes changed direction between contrasts and can therefore occur in both up- and downregulated sets within a phase.

### GO enrichment and Nair integration

GO Biological Process enrichment was performed separately for upregulated and downregulated genes in each phase. The Nair peak-to-gene file contains 738,992 associations (256,363 unique peaks; 14,743 genes). Within the 53 human persistent-rejuvenation genes, the prior analysis identified 2,518 associated elements linked to 45 genes and a high-confidence subset of 664 elements linked to 38 genes. Element-to-moving-boundary distances were evaluated across transitions and marks.

## Functional interpretation and candidate regulatory elements

GO enrichment showed phase-specific functions. Early-contraction upregulated genes were enriched for ribosome biogenesis (130 genes), DNA replication (103) and chromosome segregation (98); downregulated genes included extracellular-matrix organization (52), connective-tissue development (49) and adhesion. Intermediate-expansion terms included epithelial polarity, junction organization and microtubule transport (up), and axon guidance, chemotaxis and junction assembly (down). Late-contraction upregulated genes included meiotic/germ-cell annotations; downregulated genes included actin organization and stress responses.

The GO figure distinguishes FDR-supported from nominal-P terms. Intermediate-expansion upregulated terms did not meet FDR < 0.05 and are exploratory.

**Original report figure placeholder:** Integrated analysis of the 53 human persistent-rejuvenation genes: median distances of Nair elements to moving H3K27ac/H3K27me3 boundaries across transitions, plus the d11→d15 H3K27ac expansion candidates. The original embedded figure is not reproduced in this text companion.

### Persistent-rejuvenation genes and candidate elements

For d11→d15 H3K27ac expansion, four genes had Nair elements within 50 kb:

| Gene | Nair elements within 50 kb / total | Fraction | Median distance |
|---|---:|---:|---:|
| GBP4 | 1/3 | 33.3% | 33.608 kb |
| MET | 7/27 | 25.9% | 16.196 kb |
| CDC14B | 1/4 | 25.0% | 25.880 kb |
| ZNF331 | 4/40 | 10.0% | 2.321 kb |

These are proximity candidates, not evidence of regulation or causality.

## Interpretation, limitations and next steps

The analyses associate the three H3K27me3 regimes with distinct expression/GO signatures and nominate Nair-linked elements near moving boundaries. Limitations include two biological replicates per Chen state, microarray expression data, nominal-P GO terms for intermediate-expansion up genes, distance-cutoff sensitivity and the mouse–human species difference. Ortholog-based overlap with the 53 human genes remains incomplete; proximity does not establish causality.

Next, mouse genes will be mapped to human orthologs and compared with the 53-gene set and Nair candidates.

## References

- Chen, J., Chen, X., Li, M., et al. (2016). Hierarchical Oct4 binding in concert with primed epigenetic rearrangements during somatic cell reprogramming. *Cell Reports*, 14(6), 1540–1554. https://doi.org/10.1016/j.celrep.2016.01.013. GEO: GSE67462 (expression) and GSE67520 (ChIP-seq).
- Gill, D., Parry, A., Santos, F., et al. (2022). Multi-omic rejuvenation of human cells by maturation phase transient reprogramming. *eLife*, 11, e71624. https://doi.org/10.7554/eLife.71624. GEO: GSE165177.
- Nair, S., Ameen, M., Sundaram, L., et al. (2023). Deep learning the cis-regulatory code of chromatin dynamics during cellular reprogramming. *bioRxiv*. https://doi.org/10.1101/2023.10.04.560808.
- BIOM/CIS/MTR 5350. (2026). Final Project Specifications. Course handout.

---
**Draft status:** This is a text companion to the saved DOCX draft, not a final validated result. The numerical summaries above are transcribed from the project draft and should be checked against the corresponding input tables and final analysis output before submission.
