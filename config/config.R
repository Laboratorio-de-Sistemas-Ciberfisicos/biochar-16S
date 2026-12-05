# config/config.R
# Single place for paths and global parameters. Edit only this file when moving computers.

library(here)   # paths relative to the project root (biochar-16S.Rproj)

# ---- External inputs (NOT in the repository) ----
RAW_RUN_DIR   <- "C:/Datos_Gen_Omar/20260803M16SACMIChKa-513828433/BCLConvert_08_04_2026_07_40_13Z-946515574"
PREV_RDATA    <- "C:/Datos_Gen_Omar/analisis_16S/rds/sesion_completa.RData"  # previous run, reference only
SILVA_TRAIN   <- "C:/Datos_Gen_Omar/analisis_16S/db/silva_train.fa"
SILVA_SPECIES <- "C:/Datos_Gen_Omar/analisis_16S/db/silva_species.fa"

# ---- Project folders ----
DIR <- list(
  meta     = here("data", "metadata"),
  external = here("data", "external"),
  inter    = here("data", "intermediate"),   # heavy .rds checkpoints (git-ignored)
  proc     = here("data", "processed"),
  fig_main = here("figures", "main"),
  fig_supp = here("figures", "supplementary"),
  val      = here("validation"),
  docs     = here("docs"))
invisible(lapply(DIR, dir.create, recursive = TRUE, showWarnings = FALSE))

# ---- Run and design constants ----
RUN_ID        <- "20260803M16SACMIChKa"
SAMPLE_PREFIX <- "20260803M16SACMI"
N_SAMPLES     <- 20
TEMP_C        <- c(M = 37, T = 55)   # PROVISIONAL: Methods 2.1 says 35 C; confirm with O. Cortes

# ---- Primers (V3-V4, 341F / 805R) ----
PRIMER_F <- "CCTACGGGNGGCWGCAG"       # 17 nt
PRIMER_R <- "GACTACHVGGGTATCTAATCC"   # 21 nt

# ---- Nextera XT v2 index sequences (verify against Illumina Index Adapters Pooling Guide) ----
I7_SEQ <- c(N704 = "TCCTGAGC", N705 = "GGACTCCT", N706 = "TAGGCATG")
I5_SEQ <- c(S502 = "CTCTCTAT", S503 = "TATCCTCT", S505 = "GTAAGGAG", S506 = "ACTGCATA",
            S507 = "AAGGAGTA", S508 = "CTAAGCCT", S510 = "CGTCTAAT", S511 = "TCTCTCCG")

# ---- Reproducibility and compute ----
SEED      <- 20260803
N_THREADS <- max(1, parallel::detectCores() - 2)   # leave 2 cores free for Windows
set.seed(SEED)

# ---- DADA2 parameters (Phase 2) ----
TRUNC_LEN    <- c(245, 245)  # reads are 246-250 nt after BCLConvert trimming; 250 discarded ~43% of reads
TRIM_LEFT    <- c(17, 21)    # remove primers 341F (17 nt) and 805R (21 nt)
MAX_EE       <- c(2, 2)      # max expected errors per read (R1, R2)
TRUNC_Q      <- 2
AMPLICON_LEN <- 426          # V3-V4 length without primers
MIN_OVERLAP  <- 12           # used later by mergePairs
FORCE_RERUN  <- FALSE        # TRUE = recompute steps even if a saved checkpoint exists
SEQ_LEN      <- c(370, 435)  # archaeal V3-V4 (methanogens) = 382-387 bp; bacteria 400-430 bp
# Original
# SEQ_LEN      <- c(395, 435)  # accepted merged-amplicon length range (bp), same as previous run






