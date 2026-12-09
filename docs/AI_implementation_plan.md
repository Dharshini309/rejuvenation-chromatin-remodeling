# Implementation plan, human decisions and verification

This plan was developed with an AI assistant (Claude); see `AI_prompt_history.md` for the prompts. The student owns every decision listed under "Human decisions" and checked every result listed under "Verification".

## 1. Question and hypothesis

* **Question.** During OSKM reprogramming of MEFs, does H3K27me3 domain geometry change in distinct phases? Do the promoters that gain or lose H3K27me3 change expression in the same transitions, and in the direction expected for a repressive mark?
* **Hypothesis.** H3K27me3 boundaries go through an early contraction, an intermediate expansion and a late contraction. Promoters newly covered by H3K27me3 are down-regulated and promoters uncovered are up-regulated, relative to unchanged genes. The genes following this rule in each phase reflect phase-specific programs: loss of fibroblast identity early, then epithelial/pluripotency programs.

## 2. Data
* GSE67520 (Chen et al. 2016): processed ChIP-seq peak BED files for H3K27me3 and H3K27ac at d0, d1, d3, d5, d7, d11, d15, d18 and iPSC. The pipeline downloads them from GEO.
* GSE67462: expression arrays for the same states, two replicates each. The pipeline uses a gene-level log2 matrix committed in `data/`; it can also rebuild that matrix from the GEO series matrix.
* UCSC refGene (mm9) for TSSs. GO (`go-basic.obo`, MGI GAF) for enrichment.

## 3. Workflow (`run_pipeline.py`, steps 1–8)
1. Download the peaks and record MD5s.
2. Merge peaks with gaps of 25 kb or less into domains.
3. Match left and right edges between adjacent days by reciprocal nearest neighbour (≤ 250 kb). Moves of ≤ 5 kb are stationary; otherwise classify as expansion or contraction.
4. Compute the expansion fraction per transition. Test it with an exact binomial test vs 0.5, apply BH correction, and add Wilson 95% CIs → Fig 1A.
5. Check sensitivity to the merge distance (10/25/50 kb) and the stationary tolerance (±2/5/10 kb) → Fig S1.
6. Fit moderated t-tests (limma eBayes) for each successive contrast. DEG = |log2FC| ≥ 1 and BH q < 0.05.
7. Classify each gene's promoter per transition as Gained / Lost / No change in H3K27me3. Compare log2FC with Mann–Whitney tests and concordant-DEG rates with Fisher tests, BH-adjusted → Fig 1B.
8. Pool concordant genes (gained & down, lost & up) per phase and run GO BP over-representation (hypergeometric, BH) → Fig 2.

## 4. Human decisions (student)
* Use the Chen time course as the single system for the whole story.
* **Drop the Nair / human persistent-rejuvenation comparison**, because human element coordinates cannot be compared with mouse boundaries. The earlier work stays in `legacy/`.
* Parameters carried over from the student's earlier boundary analysis: 25-kb merge, 250-kb matching window, ±5-kb stationary tolerance, and the phase grouping (d0–d3 / d3–d11 / d11–d18).
* DEG thresholds |log2FC| ≥ 1 and BH q < 0.05, the same as the earlier DEG analysis.
* Use promoter coverage change (gain/loss) as the link between chromatin and expression, rather than an arbitrary distance window.
* Report both H3K27me3 and H3K27ac in Fig 1A, without assuming they mirror each other.
* Run everything in CoCalc from a public GitHub clone.

## 5. Choices proposed by the AI and accepted by the student
* Reciprocal nearest-neighbour ties are broken toward the smaller coordinate, so the output is deterministic.
* Statistics: binomial test plus Wilson CI for Fig 1A; Mann–Whitney and Fisher with BH for Fig 1B; hypergeometric with BH for GO.
* One TSS per gene (longest RefSeq transcript). The mm9/mm10 build is chosen from H3K27ac promoter overlap: 0.47 for mm9 vs 0.16 for mm10, so mm9.
* GO terms of 10–500 genes; annotations include electronic (IEA) evidence, as in org.Mm.eg.db.
* "No change" (stably covered plus never covered) is the reference group.

## 6. Verification performed
* **Unit tests** (`tests/`) check the merge rule, reciprocal matching, classification, BH and the Wilson CI, plus `limma_lite` against limma (inmoose port).
* **Synthetic end-to-end runs** with planted effects. The planted expansion bias, expression shifts, genome build and GO term were all recovered.
* **Real CoCalc run** (committed notebook):
  * Recomputed H3K27me3 expansion fractions match the draft table exactly (34.9 … 24.7%).
  * The draft's H3K27ac values did not reproduce and were corrected in the report.
  * Sample-to-day assignment was checked against the GEO titles.
* **Known limitations:**
  * One ChIP-seq replicate per time point, and processed peak calls only.
  * Two expression replicates per state.
  * Expression values come from the committed gene matrix; the GEO rebuild (`EXPRESSION_SOURCE="geo"`) may shift DEG counts slightly.
  * Gene-transition records are pooled within each phase.
  * The results are associations in time and do not show causality.
