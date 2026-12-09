"""
Central configuration for the GSE67520 chromatin-domain boundary pipeline.

Every analysis parameter lives here so that the methods section of the
write-up, the code, and the figure always agree. Change a value here and
re-run `python run_pipeline.py` to regenerate every downstream output.

Data source
-----------
Chen J, et al. (2016) Hierarchical Oct4 binding in concert with primed
epigenetic rearrangements during somatic cell reprogramming. Cell Reports
14(6):1540-1554. GEO series GSE67520 (mouse ChIP-seq, MEF -> iPSC time course).

We use the authors' processed peak calls ("*_peaks.bed", one per sample) and
do NOT re-align FASTQ files: the course storage limit (50 GB) makes raw-read
processing of 18 ChIP-seq libraries impractical, and the question here is
about domain *geometry* across time, which the published peak calls capture.
"""

from pathlib import Path

# ----------------------------------------------------------------------------
# Paths (all relative to the repository root -> no personal computer paths)
# ----------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = REPO_ROOT / "data" / "raw" / "GSE67520"          # downloaded peak BEDs
DOMAIN_DIR = REPO_ROOT / "data" / "processed" / "domains"  # merged domains
TABLE_DIR = REPO_ROOT / "results" / "tables"
FIG_DIR = REPO_ROOT / "results" / "figures"

# ----------------------------------------------------------------------------
# Samples: GEO sample accession and the file name GEO/ArrayExpress use.
# Time points are days of doxycycline (OSKM) induction; "iPSC" is the
# established iPS line and is treated as a terminal reference state.
# ----------------------------------------------------------------------------
TIMEPOINTS = ["d0", "d1", "d3", "d5", "d7", "d11", "d15", "d18", "iPSC"]

SAMPLES = {
    "H3K27me3": {
        "d0": ("GSM1648669", "GSM1648669_K27me3_d0_peaks.bed"),
        "d1": ("GSM1648670", "GSM1648670_K27me3_d1_peaks.bed"),
        "d3": ("GSM1648671", "GSM1648671_K27me3_d3_peaks.bed"),
        "d5": ("GSM1648672", "GSM1648672_K27me3_d5_peaks.bed"),
        "d7": ("GSM1648673", "GSM1648673_K27me3_d7_peaks.bed"),
        "d11": ("GSM1648674", "GSM1648674_K27me3_d11_peaks.bed"),
        "d15": ("GSM1648675", "GSM1648675_K27me3_d15_peaks.bed"),
        "d18": ("GSM1648676", "GSM1648676_K27me3_d18_peaks.bed"),
        "iPSC": ("GSM1648677", "GSM1648677_K27me3_ipsc_peaks.bed"),
    },
    "H3K27ac": {
        "d0": ("GSM1648651", "GSM1648651_K27ac_d0_peaks.bed"),
        "d1": ("GSM1648652", "GSM1648652_K27ac_d1_peaks.bed"),
        "d3": ("GSM1648653", "GSM1648653_K27ac_d3_peaks.bed"),
        "d5": ("GSM1648654", "GSM1648654_K27ac_d5_peaks.bed"),
        "d7": ("GSM1648655", "GSM1648655_K27ac_d7_peaks.bed"),
        "d11": ("GSM1648656", "GSM1648656_K27ac_d11_peaks.bed"),
        "d15": ("GSM1648657", "GSM1648657_K27ac_d15_peaks.bed"),
        "d18": ("GSM1648658", "GSM1648658_K27ac_d18_peaks.bed"),
        "iPSC": ("GSM1648659", "GSM1648659_K27ac_ipsc_peaks.bed"),
    },
}

# Download mirrors, tried in order. GEO stores sample supplementary files
# gzipped; the EBI BioStudies mirror (E-GEOD-67520) stores them uncompressed.
DOWNLOAD_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1648nnn/{gsm}/suppl/{fname}.gz",
    "https://ftp.ebi.ac.uk/biostudies/fire/E-GEOD-/520/E-GEOD-67520/Files/{fname}",
]

# ----------------------------------------------------------------------------
# Analysis parameters (these are the numbers quoted in the Methods)
# ----------------------------------------------------------------------------
# Peaks separated by <= this many bp are merged into one domain
# (same rule as `bedtools merge -d 25000`).
MERGE_DISTANCE_BP = 25_000

# A boundary in day A is matched to a boundary in day B only if each is the
# other's nearest same-orientation edge on the same chromosome AND they are
# no more than this far apart.
MAX_MATCH_DISTANCE_BP = 250_000

# Matched boundaries that move <= this distance are called "stationary".
STATIONARY_TOLERANCE_BP = 5_000

# Restrict to the assembled mouse chromosomes; unplaced/random contigs and
# chrM have unreliable domain structure.
KEEP_CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"]

# Adjacent transitions analysed (d18 -> iPSC is included as a reference step).
TRANSITIONS = list(zip(TIMEPOINTS[:-1], TIMEPOINTS[1:]))

# Project-defined phases of the OSKM time course (descriptive grouping of
# adjacent transitions, not an estimated change-point model).
PHASES = {
    "Early contraction": ["d0_d1", "d1_d3"],
    "Intermediate expansion": ["d3_d5", "d5_d7", "d7_d11"],
    "Late contraction": ["d11_d15", "d15_d18"],
    "iPSC reference": ["d18_iPSC"],
}

# Values reported in the draft write-up (fraction of non-stationary matched
# boundaries that expand). Used ONLY to print a side-by-side check; they are
# never used in any calculation.
WRITEUP_EXPANSION_PCT = {
    "H3K27me3": {"d0_d1": 34.9, "d1_d3": 38.9, "d3_d5": 55.9, "d5_d7": 62.1,
                 "d7_d11": 65.2, "d11_d15": 30.0, "d15_d18": 24.7},
    "H3K27ac": {"d0_d1": 49.2, "d1_d3": 72.3, "d3_d5": 53.1, "d5_d7": 65.3,
                "d7_d11": 64.8, "d11_d15": 27.5, "d15_d18": 58.0},
}

# Parameter grid for the robustness (sensitivity) analysis in step 5.
SENSITIVITY_MERGE_BP = [10_000, 25_000, 50_000]
SENSITIVITY_STATIONARY_BP = [2_000, 5_000, 10_000]

# ============================================================================
# RNA part (steps 6-8): Chen GSE67462 expression linked to the same domains
# ============================================================================
EXPR_DIR = REPO_ROOT / "data" / "raw" / "GSE67462"
ANNOT_DIR = REPO_ROOT / "data" / "raw" / "annotation"

# Affymetrix Mouse Gene 1.0 ST (GPL6246), 9 states x 2 replicates, RMA log2.
SERIES_MATRIX_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67462/matrix/GSE67462_series_matrix.txt.gz",
]
PLATFORM_ANNOT_URLS = [  # probe -> gene symbol; first that works is used
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6246/annot/GPL6246.annot.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6246/soft/GPL6246_family.soft.gz",
]
# Sample -> state map for GSE67462, taken from the GEO sample titles
# ("Reprogramming_cells_at_day3_rep1", ..., "iPSC_rep2"). Listed explicitly
# so the assignment never depends on text parsing; any GSM not listed here
# is assigned by parsing its title.
GSE67462_SAMPLE_MAP = {
    "GSM1647454": "d0",  "GSM1647455": "d0",
    "GSM1647456": "d1",  "GSM1647457": "d1",
    "GSM1647458": "d3",  "GSM1647459": "d3",
    "GSM1647460": "d5",  "GSM1647461": "d5",
    "GSM1647462": "d7",  "GSM1647463": "d7",
    "GSM1647464": "d11", "GSM1647465": "d11",
    "GSM1647466": "d15", "GSM1647467": "d15",
    "GSM1647468": "d18", "GSM1647469": "d18",
    "GSM1647470": "iPSC", "GSM1647471": "iPSC",
}

# Where expression comes from.
#   "frozen" (default; used for every figure and number in the report):
#       data/GSE67462_gene_expression_FROZEN.tsv - gene x replicate log2 matrix
#       derived earlier (in R) from the GEO series matrix of GSE67462.
#   "geo": rebuild the gene matrix directly from the GEO series matrix. GSE67462
#       was processed with a RefSeq-based custom CDF, so probe IDs look like
#       "NM_001001130.2_at"; they are mapped to gene symbols through UCSC
#       refGene (mm10) accession -> symbol. Gene-level values can differ
#       slightly from the frozen matrix (probe collapsing), so DEG counts shift.
#   "auto": try "geo", fall back to "frozen" if it fails.
EXPRESSION_SOURCE = "frozen"
FROZEN_EXPRESSION_CANDIDATES = [
    REPO_ROOT / "data" / "GSE67462_gene_expression_FROZEN.tsv",
    REPO_ROOT / "GSE67462_gene_expression_FROZEN.tsv",
]
FROZEN_GSM = {f"{s}_rep{r}": gsm for (s, r), gsm in zip(
    [(s, r) for s in TIMEPOINTS for r in (1, 2)], list(GSE67462_SAMPLE_MAP))}

# Differential expression between successive states (same as the draft write-up)
DEG_LOG2FC = 1.0
DEG_FDR = 0.05

# Gene TSS annotation (UCSC refGene). GENOME_BUILD = "auto" lets step 7 pick
# the build whose promoters best match the H3K27ac peaks (a sanity check that
# peak and gene coordinates are on the same assembly); or set "mm9" / "mm10".
GENOME_BUILD = "auto"
REFGENE_URLS = {
    b: [f"https://hgdownload.soe.ucsc.edu/goldenPath/{b}/database/refGene.txt.gz",
        f"https://hgdownload.cse.ucsc.edu/goldenPath/{b}/database/refGene.txt.gz"]
    for b in ("mm9", "mm10")
}

# Gene Ontology (Biological Process) for step 8
GO_OBO_URLS = ["https://current.geneontology.org/ontology/go-basic.obo",
               "http://purl.obolibrary.org/obo/go/go-basic.obo"]
GO_GAF_URLS = ["https://current.geneontology.org/annotations/mgi.gaf.gz"]
GO_MIN_SIZE, GO_MAX_SIZE = 10, 500   # term sizes tested (genes in universe)
GO_MIN_SET = 5                       # smallest gene set worth testing
GO_TOP_TERMS = 5                     # terms shown per gene set in Fig 2
