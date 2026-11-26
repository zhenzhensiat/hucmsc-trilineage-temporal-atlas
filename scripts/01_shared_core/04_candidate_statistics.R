# Compile summary statistics for within-lineage sparse and network-hub candidates.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

log_step("14B_CAND", "Candidate statistics table")

LINEAGE_COLORS_NAME <- function(x) {
  c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")[[x]]
}

LINEAGE_DIRS <- c(Adi = "AdipoMSC", Ost = "OstMSC", Cho = "ChoMSC")
TPS <- c("4d", "7d", "14d", "21d")

rows <- list()
for (lin in names(LINEAGE_DIRS)) {
  ddir <- file.path(BASE_DIR, LINEAGE_DIRS[[lin]], "data")
  ml  <- read.csv(file.path(ddir, "ML_09D_final_genes.csv"), stringsAsFactors = FALSE)
  ppi <- read.csv(file.path(ddir, "PPI_09F_hub_genes.csv"), stringsAsFactors = FALSE)

  for (i in seq_len(nrow(ml))) {
    rows[[length(rows) + 1]] <- data.frame(
      Lineage = LINEAGE_COLORS_NAME(lin), Gene = ml$symbol[i], Source = "Sparse selection",
      SelectingAlgorithm = ml$source_algos[i],
      Freq_LASSO = ml$lasso_freq[i], Freq_RF = ml$rf_freq[i], Freq_SVM = ml$svm_freq[i],
      Degree = NA_real_, CentralityTopN = NA_real_, stringsAsFactors = FALSE)
  }
  for (i in seq_len(nrow(ppi))) {
    rows[[length(rows) + 1]] <- data.frame(
      Lineage = LINEAGE_COLORS_NAME(lin), Gene = ppi$symbol[i], Source = "Network hub",
      SelectingAlgorithm = NA_character_,
      Freq_LASSO = NA_real_, Freq_RF = NA_real_, Freq_SVM = NA_real_,
      Degree = ppi$degree[i], CentralityTopN = ppi$n_topN[i], stringsAsFactors = FALSE)
  }
}
cand <- do.call(rbind, rows)

for (lin in names(LINEAGE_DIRS)) {
  idx <- which(cand$Lineage == LINEAGE_COLORS_NAME(lin))
  ddir <- file.path(BASE_DIR, LINEAGE_DIRS[[lin]], "data")
  dr  <- readRDS(file.path(ddir, "deg_results.rds"))
  tpm <- readRDS(file.path(ddir, "tpm_filtered.rds"))
  ctl <- grepl("C[0-9]+$", colnames(tpm))
  mean_ind <- rowMeans(tpm[, !ctl, drop = FALSE])
  mean_ctl <- rowMeans(tpm[,  ctl, drop = FALSE])

  for (k in idx) {
    g <- cand$Gene[k]
    eid <- NA_character_
    for (tp in TPS) {
      w <- dr$wald_by_time[[tp]]
      hit <- which(!is.na(w$hgnc_symbol) & w$hgnc_symbol == g)
      if (length(hit)) {
        cand[[paste0("log2FC_", tp)]][k] <- w$log2FoldChange[hit[1]]
        cand[[paste0("padj_", tp)]][k]   <- w$padj[hit[1]]
        if (is.na(eid)) eid <- w$ensembl_id[hit[1]]
      }
    }
    cand$MeanTPM_induced[k] <- if (!is.na(eid)) mean_ind[[eid]] else NA
    cand$MeanTPM_control[k] <- if (!is.na(eid)) mean_ctl[[eid]] else NA
  }
}

write.csv(cand, file.path(CROSS_DATA, "14B_candidate_statistics.csv"), row.names = FALSE)
log_step("14B_CAND", sprintf("Candidate table: %d records, %d unique genes",
                             nrow(cand), length(unique(cand$Gene))))

counts <- as.data.frame(table(cand$Lineage, cand$Source))
write.csv(counts, file.path(CROSS_DATA, "14B_candidate_counts.csv"), row.names = FALSE)

long <- reshape(cand[, c("Lineage", "Gene", "Source", TPS %>% paste0("log2FC_", .))],
                varying = paste0("log2FC_", TPS), v.names = "LFC",
                timevar = "Timepoint", times = TPS, direction = "long")
long$Source <- factor(long$Source, levels = c("Sparse selection", "Network hub"))
long$Timepoint <- factor(long$Timepoint, levels = TPS)
long$Lineage <- factor(long$Lineage, levels = LINEAGE_ORDER)
ord <- unique(paste(cand$Lineage, cand$Source, cand$Gene, sep = "|"))
long$Row <- factor(paste(long$Lineage, long$Source, long$Gene, sep = "|"), levels = rev(ord))
row_parts <- strsplit(as.character(long$Row), "|", fixed = TRUE)
long$Lineage <- factor(vapply(row_parts, `[`, character(1), 1), levels = LINEAGE_ORDER)
long$Source  <- factor(vapply(row_parts, `[`, character(1), 2),
                       levels = c("Sparse selection", "Network hub"))

p <- ggplot(long, aes(x = Timepoint, y = Row, fill = LFC)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = ifelse(abs(LFC) >= 2, sprintf("%.1f", LFC), "")),
            size = 2.2, colour = ifelse(abs(long$LFC) >= 3.8, "white", "black")) +
  facet_grid(Lineage + Source ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-6, 6), oob = scales::squish,
                       name = "log2FC") +
  scale_y_discrete(labels = function(x) vapply(strsplit(x, "|", fixed = TRUE), `[`, character(1), 3)) +
  labs(x = NULL, y = NULL, title = "Candidate discriminators and network hubs") +
  theme_bindlab(base_size = 9) +
  theme(axis.text.y = element_text(face = "italic", size = 6.5),
        strip.text.y = element_text(size = 6.5, angle = 0),
        panel.grid = element_blank())

save_cross_fig(p, "14B_candidate_panel", "14B_CandidatePanel",
               width = 4.6, height = 9.0, caption = NULL)
log_step("14B_CAND", "Fig 5 saved.")
log_step("14B_CAND", "COMPLETE")
