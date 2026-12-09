# AI implementation plan and use record

## Project purpose
Build a reproducible computational workflow to examine temporal H3K27me3 boundary movement, phase-specific transcriptional changes, GO Biological Process enrichment, Nair regulatory-element associations, and the human persistent-rejuvenation reference set.

## Human-defined scientific decisions
- The project uses the Chen temporal mouse reprogramming expression and chromatin datasets.
- The current phase grouping is: early contraction (d0→d1, d1→d3), intermediate expansion (d3→d5, d5→d7, d7→d11), and late contraction (d11→d15, d15→d18).
- The analysis focuses only on H3K27me3 and uses the existing reciprocal-matched H3K27me3 movement table rather than repeating peak calling or boundary matching.
- Phase-specific DEG lists are based on adjusted p-value < 0.05 and are summarized separately for up- and downregulated genes.
- GO Biological Process over-representation analysis uses the genes represented in the supplied DEG results as the background.
- The Nair high-confidence gene-linked regulatory-element subset is treated as an existing processed input; its upstream confidence threshold is not assumed.
- The 53 human persistent-rejuvenation genes are kept distinct from mouse DEGs unless an explicit orthology mapping is added.
- Genomic distances are not calculated across coordinate sets unless species and genome assembly compatibility is verified.

## AI assistance used
AI assistance was used to:
- organize the repository and input/output folder structure;
- draft an end-to-end R Markdown workflow;
- identify expected input schemas and add file validation;
- write code for expression visualization, boundary movement summaries, phase-specific DEG tables, GO enrichment, and Nair element summaries;
- document reproducibility checks and methodological limitations.

## Student verification required
Before submission, the student should:
1. Verify every input file against the original project output and source accession.
2. Confirm that the DEG significance threshold and phase grouping match the analysis intended for the report.
3. Check the GO output and compare it with the previously generated phase-specific GO figure; document any differences in gene selection, universe, or p-value correction.
4. Confirm the species and genome assembly for Nair regulatory-element coordinates before any distance calculation with chromatin boundaries.
5. Knit the notebook from a clean R environment in CoCalc and confirm that all outputs are created.
6. Review the biological interpretation and all figure captions personally.

## Prompt/chat history
Include the relevant AI conversation export or a concise transcript in this folder, as required by the course project specifications. This file is a summary of AI-assisted implementation, not a substitute for the actual conversation history.