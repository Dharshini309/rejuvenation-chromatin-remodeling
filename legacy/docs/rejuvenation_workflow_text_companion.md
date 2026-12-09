# Rejuvenation workflow overview

**Text companion transcribed from the saved project workflow DOCX on 2026-12-08.**

## Overall project title

Persistent rejuvenation is distinct from pluripotency and linked to H3K27me3 interface remodeling.

## Professor's analysis plan (as recorded)

1. Identify 1,508 aging genes, then 684 iPSC-opposed genes, resulting in 105 persistent-rejuvenation genes. A 53-gene subset was later replicated/used for the follow-up work, based on human fibroblast aging and the Gill dataset.
2. For the 105 genes, 73 genes were linked to regulatory elements from Nair's Stanford dataset, corresponding to 713 regulatory elements. These elements were considered in relation to chromatin opening/closing measured by ATAC in early-transient and persistent phases.
3. Characterize H3K27me3 boundary direction across temporal days (expansion and contraction), and match ATAC peaks to domain boundaries to calculate distances.
4. Calculate median H3K27 domain distance from identified regulatory elements, using proximity thresholds within 10 kb and within 50 kb of either edge for rejuvenation-linked genes and background genes. Regulatory elements were categorized as early transient, late transient, early persistent, late persistent, open-to-close, or stable/mixed.
5. Use simulations to predict genes during the intermediate exposure window; median distance noted in the working plan was 14.4 kb.
6. Test retention of the 105-gene program after OSKM withdrawal.
7. Examine H3K27 regulators during OSKM, including EZH2, SUV proteins, KDMs, and HDACs.

## Individual analysis notes (as recorded)

1. A 53-gene persistent set was selected from the professor's larger set (the workflow document says 103 genes in this section; the earlier summary notes refer to 105, so confirm the exact source list/version).
2. The 53 genes were correlated to approximately 700 Nair regulatory elements.
3. Mouse data were used to establish temporal domain-boundary movement.
4. DEGs across conditions were identified and intended to be correlated to domains to identify early/late gene associations.
5. Intermediate domain median distance was to be assessed.
6. Results were to be matched with Gill human genes to distinguish rejuvenation and iPSC-opposed genes.
7. H3K27 regulator expression was to be examined.

## Interpretation and cautions

- These notes describe the broader intended research workflow, not proof that every analysis step was completed or validated.
- The 14.4-kb value is a project note and should be supported by its original output before it is reported as a final statistic.
- The current GitHub workflow has separate human and mouse analyses. Do not directly compare human regulatory-element coordinates with mouse chromatin boundaries without documented orthology and compatible coordinate transformation.
- ATAC-linked categories should only be claimed where the relevant ATAC input and classification table are actually included.

See also [day10_age_reversal_choice.md](day10_age_reversal_choice.md), [reference_datasets.md](reference_datasets.md), and [project_asset_inventory.md](project_asset_inventory.md).
