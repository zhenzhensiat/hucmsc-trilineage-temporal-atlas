# Project configuration, shared parameters, and path utilities

find_repo_root <- function(start = Sys.getenv("MSC_REPO_DIR", unset = getwd())) {
  d <- normalizePath(start, winslash = "/", mustWork = FALSE)
  while (!file.exists(file.path(d, "R", "config.R")) && dirname(d) != d) {
    d <- dirname(d)
  }
  d
}

REPO_DIR <- find_repo_root()
BASE_DIR <- Sys.getenv("MSC_BASE_DIR", unset = file.path(REPO_DIR, "data"))

if (!exists("PROJECT_DIR")) {
  lineage_dir <- Sys.getenv("MSC_LINEAGE_DIR", unset = "AdipoMSC")
  PROJECT_DIR <- file.path(BASE_DIR, lineage_dir)
}

SCRIPT_DIR <- file.path(REPO_DIR, "scripts")
RAW_DIR    <- file.path(PROJECT_DIR, "data_raw")
DATA_DIR   <- file.path(PROJECT_DIR, "data")
FIG_DIR    <- file.path(PROJECT_DIR, "Figure")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(RColorBrewer)
})

options(stringsAsFactors = FALSE)

PARAMS <- list(
  diff_type   = basename(PROJECT_DIR),
  padj_cutoff = 0.05,
  lfc_cutoff  = 1,
  fig_width   = 8,
  fig_height  = 6,
  fig_dpi     = 300,
  fig_format  = "pdf"
)

.lineage_short <- switch(PARAMS$diff_type,
  "AdipoMSC" = "Adi",
  "OstMSC"   = "Ost",
  "ChoMSC"   = "Cho",
  "Diff"
)

COLORS <- list(
  treatment = c("Induced" = "#E64B35", "Control" = "#4DBBD5"),
  treatment_labels = setNames(
    c(.lineage_short, paste0(.lineage_short, "-Control")),
    c("Induced", "Control")
  ),
  timepoint = c("4d" = "#3C5488", "7d" = "#00A087", "14d" = "#F39B7F", "21d" = "#E64B35"),
  regulation = c("Up" = "#E64B35", "Down" = "#3C5488", "NS" = "grey70"),
  heatmap_col = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
)

log_step <- function(step_name, message_text) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  log_line <- sprintf("[%s] %s: %s", timestamp, step_name, message_text)
  cat(log_line, "\n")
  if (dir.exists(DATA_DIR)) {
    cat(log_line, "\n", file = file.path(DATA_DIR, "analysis_log.txt"), append = TRUE)
  }
}
