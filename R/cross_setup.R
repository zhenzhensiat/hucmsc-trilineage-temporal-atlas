# Cross-lineage analysis environment, shared palettes, and precomputed summary loader

.repo_root <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(.repo_root, "R", "config.R")) && dirname(.repo_root) != .repo_root) {
  .repo_root <- dirname(.repo_root)
}

if (!exists("BASE_DIR")) {
  BASE_DIR <- Sys.getenv("MSC_BASE_DIR", unset = file.path(.repo_root, "data"))
}
PROJECT_DIR <- file.path(BASE_DIR, "AdipoMSC")

source(file.path(.repo_root, "R", "config.R"))
source(file.path(.repo_root, "R", "theme.R"))

CROSS_DIR  <- file.path(BASE_DIR, "CrossLineage")
CROSS_DATA <- file.path(CROSS_DIR, "data")
CROSS_FIG  <- file.path(CROSS_DIR, "Figure")
for (d in c(CROSS_DATA, CROSS_FIG)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

LINEAGE_CFG <- list(
  Adi = list(dir = file.path(BASE_DIR, "AdipoMSC", "data_cross"), label = "Adipogenic",   color = "#C84B31"),
  Ost = list(dir = file.path(BASE_DIR, "OstMSC",   "data_cross"), label = "Osteogenic",   color = "#2E78A6"),
  Cho = list(dir = file.path(BASE_DIR, "ChoMSC",   "data_cross"), label = "Chondrogenic", color = "#1B8A75")
)
LINEAGE_COLORS <- c("Adipogenic" = "#C84B31", "Osteogenic" = "#2E78A6", "Chondrogenic" = "#1B8A75")
LINEAGE_ORDER  <- c("Adipogenic", "Osteogenic", "Chondrogenic")
NAVY <- "#1E3A5F"

log_step <- function(step_name, message_text) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  log_line <- sprintf("[%s] %s: %s", timestamp, step_name, message_text)
  cat(log_line, "\n")
  cat(log_line, "\n", file = file.path(CROSS_DATA, "cross_lineage_log.txt"), append = TRUE)
}

save_cross_fig <- function(plot_obj, filename, subdir,
                           width = PARAMS$fig_width, height = PARAMS$fig_height,
                           dpi = PARAMS$fig_dpi,
                           caption = "Tri-lineage comparison") {
  out_dir <- file.path(CROSS_FIG, subdir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  pdf_path <- file.path(out_dir, paste0(filename, ".pdf"))
  png_path <- file.path(out_dir, paste0(filename, ".png"))
  if (inherits(plot_obj, "gg")) {
    if (!is.null(caption)) plot_obj <- plot_obj + labs(caption = caption)
    plot_obj <- plot_obj +
      theme(
        plot.caption = element_text(face = "italic", color = "#4E5968", size = 6.5, hjust = 1),
        axis.title.y = element_text(angle = 90, vjust = 0.5),
        axis.title.y.right = element_text(angle = 90, vjust = 0.5)
      )
  }
  if (.Platform$OS.type == "windows") {
    ggsave(pdf_path, plot = plot_obj, width = width, height = height, device = cairo_pdf)
  } else {
    ggsave(pdf_path, plot = plot_obj, width = width, height = height, device = "pdf", useDingbats = FALSE)
  }
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(png_path, plot = plot_obj, width = width, height = height, dpi = dpi, device = ragg::agg_png)
  } else {
    ggsave(png_path, plot = plot_obj, width = width, height = height, dpi = dpi, device = "png")
  }
  message(sprintf("Saved %s (.pdf, .png) -> %s", filename, out_dir))
}

save_heatmap_fig <- function(ht_obj, filename, subdir,
                             width = PARAMS$fig_width, height = PARAMS$fig_height) {
  out_dir <- file.path(CROSS_FIG, subdir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  pdf_path <- file.path(out_dir, paste0(filename, ".pdf"))
  png_path <- file.path(out_dir, paste0(filename, ".png"))
  tryCatch({
    grDevices::pdf(pdf_path, width = width, height = height)
    ComplexHeatmap::draw(ht_obj)
    dev.off()
  }, error = function(e) {
    try(dev.off(), silent = TRUE)
    warning(e$message)
  })
  tryCatch({
    if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png(png_path, width = width, height = height, units = "in", res = 300)
    } else {
      grDevices::png(png_path, width = width, height = height, units = "in", res = 300)
    }
    ComplexHeatmap::draw(ht_obj)
    dev.off()
  }, error = function(e) {
    try(dev.off(), silent = TRUE)
    warning(e$message)
  })
  message(sprintf("Saved %s (.pdf, .png) -> %s", filename, out_dir))
}

if (!exists(".CROSS_DATA_LOADED") || !.CROSS_DATA_LOADED) {
  hub_final <- ml_detail <- ppi_detail <- funnel <- list()
  kinetic_cat <- kinetic_gene <- deg_counts <- gsea_counts <- list()
  ref_ranking <- hkg_diagnostic <- marker_track <- list()
  all_present <- all(vapply(LINEAGE_CFG, function(x) file.exists(file.path(x$dir, "hub_genes_final.csv")), logical(1)))
  if (all_present) {
    for (lin in names(LINEAGE_CFG)) {
      d <- LINEAGE_CFG[[lin]]$dir
      hub_final[[lin]]      <- read.csv(file.path(d, "hub_genes_final.csv"), stringsAsFactors = FALSE)
      ml_detail[[lin]]      <- read.csv(file.path(d, "ML_09D_final_genes.csv"), stringsAsFactors = FALSE)
      ppi_detail[[lin]]     <- read.csv(file.path(d, "PPI_09F_hub_genes.csv"), stringsAsFactors = FALSE)
      funnel[[lin]]         <- read.csv(file.path(d, "screening_funnel_data.csv"), stringsAsFactors = FALSE)
      kinetic_cat[[lin]]    <- read.csv(file.path(d, "Kinetic_v2_category_summary.csv"), stringsAsFactors = FALSE)
      kinetic_gene[[lin]]   <- read.csv(file.path(d, "Kinetic_v2_gene_classification.csv"), stringsAsFactors = FALSE)
      deg_counts[[lin]]     <- read.csv(file.path(d, "07A_DEG_counts.csv"), stringsAsFactors = FALSE)
      gsea_counts[[lin]]    <- read.csv(file.path(d, "07A_GSEA_term_counts.csv"), stringsAsFactors = FALSE)
      ref_ranking[[lin]]    <- read.csv(file.path(d, "Reference_gene_ranking.csv"), stringsAsFactors = FALSE)
      hkg_diagnostic[[lin]] <- read.csv(file.path(d, "traditional_HKG_diagnostic.csv"), stringsAsFactors = FALSE)
      marker_track[[lin]]   <- read.csv(file.path(d, "classic_marker_tracking.csv"), stringsAsFactors = FALSE)
    }
    ens2sym <- setNames(hub_final$Adi$symbol, hub_final$Adi$ensembl_id)
    for (lin in c("Ost", "Cho")) {
      extra <- setNames(hub_final[[lin]]$symbol, hub_final[[lin]]$ensembl_id)
      ens2sym <- c(ens2sym, extra[!names(extra) %in% names(ens2sym)])
    }
    pool_ens <- lapply(hub_final, function(df) df$ensembl_id[df$in_candidate_pool == TRUE])
    ml_ens   <- lapply(hub_final, function(df) df$ensembl_id[df$in_ML == TRUE])
    ppi_ens  <- lapply(ppi_detail, function(df) df$ensembl_id)
  }
  .CROSS_DATA_LOADED <- TRUE
}
