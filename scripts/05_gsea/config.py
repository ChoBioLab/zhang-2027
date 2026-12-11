"""
config.py  —  Single source of truth for all pipeline parameters.
Edit here; all scripts import from this file.
"""

import logging
import sys
from pathlib import Path


def setup_logging(script_name: str = __name__) -> logging.Logger:
    """
    Call once at the top of each script.
    Writes INFO+ to stdout and to outputs/logs/python.log.
    Safe to call multiple times (idempotent via handler check).
    """
    root = logging.getLogger()
    if root.handlers:
        return logging.getLogger(script_name)

    root.setLevel(logging.DEBUG)

    fmt = logging.Formatter(
        fmt="%(asctime)s  %(levelname)-8s  [%(name)s]  %(message)s",
        datefmt="%H:%M:%S",
    )

    # Console → stdout so tee in run_all.sh captures it
    ch = logging.StreamHandler(sys.stdout)
    ch.setLevel(logging.INFO)
    ch.setFormatter(fmt)
    root.addHandler(ch)

    # File → always DEBUG level for post-mortem inspection
    log_dir = OUT_DIR / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    fh = logging.FileHandler(log_dir / "python.log", mode="a", encoding="utf-8")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)
    root.addHandler(fh)

    return logging.getLogger(script_name)

# ── Paths ──────────────────────────────────────────────────────────────────
DATA_DIR = Path("data")
OUT_DIR  = Path("outputs")

FILES = {
    "ereg": DATA_DIR / "ms_good_quality_regulons_metadata.csv",
    "cnmf": DATA_DIR / "ms_cNMF_topgenes200_cleaned.csv",
}

# ── Run context label (used in output filenames) ───────────────────────────
CONTEXT = "myeloid_stromal"   # change per run, e.g. "wholeset", "myeloid_stromal"

# ── Focal TFs ──────────────────────────────────────────────────────────────
FOCAL_TFS = ["ZEB1"]

# ── eRegulon quality filters ───────────────────────────────────────────────
MIN_RHO_R2G         = 0   # |chromatin–RNA correlation| floor e.g. 0.10
MIN_IMPORTANCE_TF2G = 0   # GBM importance score floor e.g. 0.30
DIRECT_ONLY         = False  # True → exclude is_extended regulons

# ── Gene set size bounds for enrichment ───────────────────────────────────
MIN_REGULON_SIZE = 5
MAX_REGULON_SIZE = 5000      # number of target genes e.g. 2000
TOP_N_CNMF       = 100       # top N genes per cNMF program to use

# ── Statistical thresholds ────────────────────────────────────────────────
FDR_THRESHOLD  = 0.25        # standard GSEA FDR cutoff
N_PERMUTATIONS = 1000

# ── Enrichr databases ─────────────────────────────────────────────────────
ENRICHR_GENE_SETS = [
    "MSigDB_Hallmark_2020",
    "WikiPathway_2023_Human",
    "Human_Gene_Atlas",
]

ELF3_DATABASES = ENRICHR_GENE_SETS + [
    "TF_Perturbations_Followed_by_Expression",
]

KLF5_DATABASES = ENRICHR_GENE_SETS + [
    "TF_Perturbations_Followed_by_Expression",
]

DC_MAC_DATABASES = ENRICHR_GENE_SETS + [
    "CellMarker_2024",
    "TF_Perturbations_Followed_by_Expression",
]

# ── Curated biological signatures ─────────────────────────────────────────
EPITHELIAL_MARKERS = [
    "EPCAM", "CDH1", "KRT8", "KRT18"
]

DC_MARKERS = [
    "CLEC10A", "CLEC9A", "IRF8", 
    "CCR7", "LAMP3", "CD1C", "FCER1A",
]

MACROPHAGE_MARKERS = [
    "CD68", "MRC1", "CSF1R",
    "C1QA", "C1QB", "C1QC",  "LYVE1", 
    "CD163",
]

MONOCYTE_MARKERS = [
    "CD14",  "LYZ",
    "CCR2",  "VCAN", "FCN1", "S100A8",
    "S100A9"
]

SIGNATURES = {
    "Epithelial":   EPITHELIAL_MARKERS,
    "DC":           DC_MARKERS,
    "Macrophage":   MACROPHAGE_MARKERS,
    "Monocyte":     MONOCYTE_MARKERS,
}

BG_SIZE = 20_000  # approximate human protein-coding gene background

# ── Figure style: Enrichr top-terms bar charts (06_visualize.py) ──────────
FIG_HEIGHT_IN  = 4   # fixed figure height (inches); bars shrink to fit
MIN_WIDTH_IN   = 3.2   # width grows with term-label length, never below this
BAR_AREA_IN    = 1.6   # horizontal space reserved for the bars themselves
TOP_N_TERMS    = 22    # bars per panel
MAX_TERM_CHARS = 60    # only very long GO/pathway names get cut

# Journal text style (AJHG / Cell Press): Arial, 6–7 pt, 0.5 pt lines
AJHG_RC = {
    "font.family":       "sans-serif",
    "font.sans-serif":   ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size":         6,
    "axes.titlesize":    7,
    "axes.labelsize":    6,
    "xtick.labelsize":   6,
    "ytick.labelsize":   6,
    "legend.fontsize":   6,
    "axes.linewidth":    0.5,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "xtick.major.size":  2,
    "ytick.major.size":  2,
    "pdf.fonttype":      42,   # embed TrueType → text stays editable in Illustrator
    "ps.fonttype":       42,
    "mathtext.fontset":  "custom",
    "mathtext.rm":       "Arial",
    "mathtext.it":       "Arial:italic",
    "mathtext.bf":       "Arial:bold",
}

# Fixed Enrichr library → (legend label, colour). Okabe–Ito colour-blind-safe.
# Same colours in every panel and every run, so all figures share one legend.
# Keep in sync with ENRICHR_LIBRARIES in 03_pathway_enrichment.py.
ENRICHR_LIB_STYLE = {
    "MSigDB_Hallmark_2020":       ("Hallmark 2020",     "#E69F00"),
    "WikiPathway_2023_Human":     ("WikiPathways 2023", "#CC79A7"),
    "Human_Gene_Atlas":           ("Human Gene Atlas",  "#56B4E9"),
}
OTHER_LIB_CLR = "#999999"   # any library not listed above
