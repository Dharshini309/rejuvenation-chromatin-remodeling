# Day 10 age-reversal choice: rationale and interpretation

## Why Day 10 was used

In the project-specific analysis, Day 10 was used as the **discovery/selection point** for an early youthward transcriptional response during OSKM exposure. The gene-selection logic was intentionally directional rather than treating every OSKM-responsive gene as rejuvenated:

1. Begin with 1,508 robust age-associated genes from the human fibroblast aging reference (GSE113957). The old-versus-young contrast fixes the direction expected for a youthward change.
2. Retain 684 genes whose aging direction is opposed to the iPSC trajectory. This reduces the chance of calling generic dedifferentiation or pluripotency-associated activation “rejuvenation.”
3. At Day 10 in the Gill OSKM discovery/recovery series (GSE165177), identify 136 genes showing the predefined youthward and iPSC-opposed response.
4. Apply the persistence-after-withdrawal criterion to obtain the 105-gene persistent-rejuvenation program.
5. A 53-gene subset was subsequently used for the Nair regulatory-element analysis in the current repository.

The central reason for selecting Day 10 is therefore that it provides an early, interpretable discovery coordinate: genes are assessed against a direction defined independently by aging and pluripotency references, and are then filtered for retention after OSKM withdrawal. The analysis does **not** define rejuvenation as simply any change caused by OSKM.

## Why Day 10 does not mean “Day 10 is universally optimal”

Keep three concepts separate:

- **Discovery point:** Day 10 was the starting point used to identify the youthward/iPSC-opposed candidates in this project.
- **Persistence:** A candidate is stronger evidence for retained rejuvenation when its youthward direction remains after OSKM withdrawal. The 105-gene set is intended to capture this property.
- **Exposure-duration optimum:** The duration that maximizes a particular endpoint may differ by assay, cell type, OSKM system, and whether the measurement is made during exposure or after recovery.

The Day 13 result in Gill et al. (2022) concerns their maturation-phase transient reprogramming protocol and the endpoints measured in that paper. It should not be described as contradicting the Day 10 discovery point in this project. The two analyses ask related but different questions.

## Temporal interpretation used in the project

The project notes compare active OSKM response at days 10, 13, 15, and 17 with retained expression after withdrawal. The working interpretation is that intermediate exposure can retain more of the youthward program, whereas longer exposure increasingly risks movement toward the pluripotency trajectory. This should be described as a dataset- and endpoint-specific pattern, not a universal treatment recommendation.

## Important cross-species boundary

The 105-gene discovery framework and the 53-gene persistent set are human fibroblast analyses. The Chen temporal expression/chromatin work in this repository is mouse. Human gene symbols and Nair regulatory-element coordinates must not be directly intersected with mouse chromatin coordinates without a documented orthology and coordinate-liftover strategy.

## Primary references and datasets

- Gill et al. (2022), *Multi-omic rejuvenation of human cells by maturation phase transient reprogramming*, eLife 11:e71624. https://doi.org/10.7554/eLife.71624
- Human aging reference: GEO GSE113957 — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113957
- Gill OSKM discovery/recovery: GEO GSE165177 — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165177
- Independent bulk validation: GEO GSE297233 — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297233
- Independent temporal single-cell validation: GEO GSE297234 — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297234
- Chen mouse temporal expression: GEO GSE67462 — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67462
- Chen mouse chromatin data used in the project: GEO GSE67520 — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67520

## Source artifacts kept outside the Git repository

The project workspace contains presentation and report artifacts named `persistent_rejuvenation_pedagogical_slides (10).pdf`, `persistent_rejuvenation_analysis (12).pdf`, and related versions. These are not duplicated here as binaries. The scientific article is linked to its official eLife page rather than re-hosted. The main findings and analysis rationale are summarized in this repository document.
