# Persistent rejuvenation: pedagogical slide-deck summary

**Source:** `persistent_rejuvenation_pedagogical_slides (10).pdf` in the project file library.  
**This file is a study/analysis companion, not a replacement for the original 38-slide PDF.**

## Core concept

Partial reprogramming should move an old fibroblast toward a youthful fibroblast state without continuing into loss of somatic identity and an iPSC-like state. The slide deck treats durable rejuvenation as a separable state variable requiring three properties:

1. A pre-defined age-reversing direction.
2. A youthward response that remains after OSKM withdrawal.
3. An expression direction opposed to the full iPSC trajectory.

## Evidence chain and dataset roles

| Layer | Data / accession | Main role |
|---|---|---|
| Define youthful direction and discover the program | Human aging RNA GSE113957 + Gill OSKM/recovery RNA GSE165177 | Establish old-versus-young direction and select persistent, iPSC-opposed genes |
| Independent validation | GSE297233 bulk OSK and GSE297234 temporal scRNA-seq | Test the frozen 105-gene program without reselecting genes |
| Locate regulatory DNA | Fibroblast-to-iPSC scATAC/scRNA atlas | Link genes to regulatory elements and classify opening/closing trajectories |
| Locate heterochromatin interfaces | H3K9me3/H3K27me3 maps and c-JUN ChIP-seq | Measure regulatory-element proximity to repressive domain boundaries |
| Track boundary movement and timing | Human GSE35791; mouse GSE67520; Gill exposure/recovery time course | Test whether K27 boundaries move and whether induction differs from retained expression |

These datasets have different species, experimental systems, and roles. They are complementary evidence, not one matched multi-omic experiment.

## How the 105-gene program is constructed

The slide deck presents the following sequence:

- **1,508 age-associated genes:** age direction defined from human fibroblast old-versus-young expression.
- **684 iPSC-opposed genes:** excludes genes whose iPSC trajectory moves in the same direction as the desired youthful direction.
- **136 Day 10 candidates:** youthward/iPSC-opposed response during successful OSKM relative to failed-reprogramming controls.
- **105 persistent genes:** retain the youthward direction after OSKM withdrawal.

Day 10 is therefore the **active-exposure discovery/selection point** in this analysis. The post-withdrawal data are used to test persistence, not to select the initial candidates. This should not be confused with a universal claim that Day 10 is the optimal duration for every endpoint.

## Main results summarized in the deck

### Fixed gene program and validation

The 105-gene program was tested in independent human OSK/OSKM datasets without changing the gene list or youthful direction. The deck reports a youthward shift in bulk OSK and an early shift in a temporal single-cell experiment before the canonical pluripotency marker peak.

A cell-cycle sensitivity analysis removes 16 or 24 cell-cycle/chromosome/DNA-maintenance genes and reports that the remaining genes retain a youthward response. This argues against the full signature being explained solely by proliferation, although it does not replace functional rejuvenation assays.

### Regulatory accessibility trajectories

The deck reports that 73 of 105 genes are linked to 713 Nair-atlas regulatory elements. Late-transient opening was 12.0% in the rejuvenation-linked composition versus 7.2% in matched genes (reported 1.7-fold enrichment). The interpretation is that a temporary regulatory state may be associated with retained rejuvenation, rather than stable iPSC-like accessibility. This is associative evidence, not proof of a peak lineage or causality.

### H3K27me3 interface localization

Early-transient rejuvenation-linked elements were the closest regulatory class to H3K27me3 boundaries:

- Median edge distance: **14.4 kb**
- Within 10 kb of an H3K27me3 edge: **43.6%** of target elements versus **25.3%** of matched controls

The slide deck distinguishes two findings: late-transient opening is the strongest overall enrichment, whereas early-transient elements show the strongest localization to K27 interfaces. These are different questions and should not be collapsed into one claim.

### Dynamic K27 boundaries and timing

The dense mouse H3K27me3 time course is summarized as:

- Early contraction
- Intermediate expansion
- Late contraction

The model proposes that moving K27 interfaces could create transient local accessibility pulses that contribute to a slower transcriptional memory. The slides explicitly treat this as a mechanistic model consistent with the observations, not proof that a specific moving boundary opens a specific nearby regulatory element.

The exposure-duration analysis separates active induction from persistence after withdrawal. The deck reports strong retained expression for intermediate exposures around days 10–13 and a sharp drop at days 15–17, even while the active OSKM response remains high. Thus, the optimal active response need not be the optimal retained response.

### Distinct iPSC route

The deck proposes that rejuvenation and iPSC progression use separable regulatory routes. The rejuvenation-associated route is linked to transient opening near K27 interfaces and retained youthward expression. The iPSC route is described as early persistent accessibility followed by later regulatory additions and consolidation of the endogenous pluripotency network.

## Important interpretation limits

- A youthward transcriptomic coordinate is a candidate pharmacodynamic readout, not a universal measure of biological age.
- Expression, accessibility, and boundary proximity are not causal proof.
- Human Nair elements and human rejuvenation genes must not be directly overlaid on mouse Chen coordinates without an explicit orthology and coordinate-compatibility strategy.
- The 14.4-kb, 43.6%, 25.3%, 12.0%, and 7.2% values are reported by the slide-deck analysis; validate against the source tables before final publication.
- The Day 10 discovery point and the day 10–13 retention window answer different questions.

See [day10_age_reversal_choice.md](day10_age_reversal_choice.md), [reference_datasets.md](reference_datasets.md), and [project_asset_inventory.md](project_asset_inventory.md).
