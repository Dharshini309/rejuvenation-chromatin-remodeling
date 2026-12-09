# AI session record: raw-data pipeline for the display item (2026-12-09)

**Tool:** Claude, an Anthropic assistant, with shell, file and web-lookup access.
**Student prompt (verbatim):**
> "this is my Github link you can access, and this is my Final project writeup from this you know the raw file, which to run to get the plot the code should be reproducible and i have to run in cocoalc … so please start and do it"

Inputs provided: course specification (DOCX), this repository, and the draft write-up (`BIOM5350 final project.docx`).

## What the AI found
- The write-up's display item is the H3K27me3 (and H3K27ac) boundary expansion-fraction plot (d0→d1 … d18→iPSC).
- The existing R notebook rebuilt that plot from a processed table, `H3K27me3_boundary_movement_ALL_TRANSITIONS.tsv`. That table is not in the repo, so a grader could not reproduce the figure.
- The raw source is GEO **GSE67520**, which has one processed peak file per sample. The file names were taken from the EBI BioStudies mirror (E-GEOD-67520):
  - H3K27me3: GSM1648669 (d0), 670 (d1), 671 (d3), 672 (d5), 673 (d7), 674 (d11), 675 (d15), 676 (d18), 677 (iPSC)
  - H3K27ac: GSM1648651 (d0) through GSM1648659 (iPSC), in the same day order

## What the AI implemented
- `pipeline/` has five numbered steps: download → 25-kb domain merge → reciprocal nearest-edge matching → summary, statistics and Fig 1 → parameter sensitivity (Fig S1). `pipeline/config.py` holds every parameter.
- `run_pipeline.py` runs all steps in order. `notebooks/01_boundary_movement_pipeline.ipynb` runs the same steps cell by cell.
- `tests/test_pipeline.py` has unit tests with hand-checked answers for merging, reciprocal matching, classification and statistics.
- The AI ran the pipeline end to end on synthetic BED files with a known, planted expansion bias, and the planted pattern was recovered. **It could not run on the real GEO files during the session**, because the AI's sandbox has no access to NCBI or EBI downloads. The first real run happens in CoCalc.

## Method choices taken from the student's write-up (human-defined)
- Domains are formed by merging peaks with a 25-kb gap.
- Edges are matched by reciprocal nearest neighbour, same chromosome and same orientation, up to 250 kb apart.
- A move of ±5 kb or less is stationary.
- The expansion fraction is computed among non-stationary boundaries.
- Phase grouping: early contraction (d0–d3), intermediate expansion (d3–d11), late contraction (d11–d18).

## Choices the AI added. The student must confirm or change them in `config.py`
1. **Chromosome filter.** Only chr1–19, X and Y are kept; unplaced contigs and chrM are dropped.
2. **Statistics.** An exact binomial test against 0.5, BH correction across the 16 tests, and 95% Wilson confidence intervals. Boundaries are not fully independent, so the p-values are descriptive.
3. **Tie-breaking.** When two edges are equally near, the edge with the smaller coordinate is chosen. This makes the output deterministic.
4. **Sensitivity grid.** Merge distances of 10/25/50 kb crossed with stationary tolerances of ±2/5/10 kb.
5. **d18→iPSC transition.** Included as a reference step, as in the earlier figure.

## Student verification checklist
- [ ] Run `python run_pipeline.py` in CoCalc and confirm that all 18 files download and pass the MD5 manifest.
- [ ] Compare `results/tables/step04_writeup_comparison.tsv` with the draft numbers. If they differ, find out why (for example: a different peak source, a different chromosome filter, or a different merge rule), then update the write-up to the reproducible values.
- [ ] Check that Fig S1 shows the three-phase pattern holds across parameter settings before calling it robust.
- [ ] Write the figure legend and the biological interpretation yourself.

---

## Part 2: linking to the Chen RNA data (same session, 10:16)

**Student decisions (human-defined):**
- Nair regulatory elements are dropped from the project. Distances between human elements and mouse boundaries are not valid, because the coordinates come from different genomes.
- The story is finished using only the Chen data: boundary movement (Fig 1A) is linked to expression changes in the same time course (Fig 1B), followed by the genes and GO terms behind it (Fig 2).
- Everything must regenerate after `git clone`, from public files.

**AI implementation (steps 6–8):**
- **Step 6.** Downloads the GSE67462 series matrix and GPL6246 annotation. Maps probes to genes, keeping the probe with the highest mean when several measure one gene. Runs a moderated t-test for successive contrasts.
  - `limma_lite.py` re-implements limma's lmFit → contrasts.fit → eBayes. Its t-statistics match the inmoose port of limma to 1e-12 on the repo's frozen Chen matrix.
  - On that matrix it gives 2,871 / 622 / 242 / 201 / 626 / 389 / 1,776 DEGs. The draft reported 3,006 / 642 / 265 / 220 / 636 / 411 / 1,894. The pattern is the same, but the counts are 2–7% lower; the probe-to-gene mapping or a filtering step probably differs. Use the CoCalc run's numbers in the write-up.
- **Step 7.** Takes one TSS per gene (longest RefSeq transcript) and classifies each transition as gained, lost or no change in H3K27me3 coverage, using the 25-kb domains.
  - Each gain or loss is also labelled "edge" (a boundary moved over the promoter) or "de novo" (a domain appeared or disappeared).
  - The tests are a two-sided Mann–Whitney comparison of log2FC against no-change genes, and a Fisher test for concordant DEGs, BH-adjusted together.
  - The genome build is chosen automatically, from the H3K27ac promoter overlap under mm9 vs mm10.
- **Step 8.** The concordant gene sets are *silenced* (gained H3K27me3 and DEG down) and *de-repressed* (lost H3K27me3 and DEG up), pooled per phase.
  - GO BP over-representation uses MGI annotations propagated through is_a and part_of. The universe is every gene with both a TSS and expression data. Terms with 10–500 genes are tested, with BH correction within each set.

**Testing done by the AI:** unit tests (9 pass). There was also a synthetic end-to-end run with planted effects, and all of them were recovered: the mm9 build was picked correctly (0.74 vs 0.06 promoter overlap), the expression shifts were detected, and the planted GO term ranked first.
**Not yet done:** a run on the real GEO data, which the AI's sandbox cannot download. The student runs it in CoCalc.

**Choices the student should confirm:**
- One TSS per gene, from the longest transcript.
- "No change" as the reference group (it includes both stably covered and never-covered genes).
- Gene-transition records pooled within each phase.
- GO term-size limits of 10–500.
- GO annotations including electronic (IEA) evidence, which matches what org.Mm.eg.db / clusterProfiler use.

**Update, 10:50.** In CoCalc, step 6 produced an empty gene table. The real GEO files couldn't be inspected from the AI's sandbox, so two changes were made:
1. Step 6 now prints diagnostics for each stage: values read, probe IDs in each file, how many IDs overlap, and genes kept.
2. Step 6 now falls back to the committed replicate-level matrix (`GSE67462_gene_expression_FROZEN.tsv`) if the GEO route fails. The source used is written to `step06_expression_source.tsv`.

Until the GEO route works, the report should state that expression values came from the frozen matrix.
