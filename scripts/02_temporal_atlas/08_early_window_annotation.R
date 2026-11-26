# Functional annotation of the early 4-day chondrogenic transient window.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15N"
OUT <- file.path(CROSS_DATA, "15N"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; SYM <- J$SYM
core_ids <- c(J$core_up, J$core_down); HYPOXIA <- J$HYPOXIA_3D
layer <- read.csv(file.path(CROSS_DATA, "15K2", "15K2_gene_layers.csv"), stringsAsFactors = FALSE)

cho4 <- layer %>% filter(lineage == "Cho", onset == "4d", stratum == "early, transient")
idx4 <- which(cd$Lineage == "Cho" & cd$Treatment == "Induced" & cd$Time == "4d")
cho4$tpm4 <- rowMeans(tpm[cho4$ensembl_id, idx4, drop = FALSE])
cho4$expressed <- cho4$tpm4 >= 10
cho4$hypoxia <- cho4$symbol %in% HYPOXIA
cho4$in_core <- cho4$ensembl_id %in% core_ids
write.csv(cho4, file.path(OUT, "15N_cho4d_transient_genes.csv"), row.names = FALSE)

summ <- cho4 %>% group_by(layer) %>%
  summarise(n = n(), n_expressed = sum(expressed), n_hypoxia = sum(hypoxia),
            n_core = sum(in_core), .groups = "drop")
write.csv(summ, file.path(OUT, "15N_cho4d_summary.csv"), row.names = FALSE)

go_out <- NULL
if (requireNamespace("clusterProfiler", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })
  syms <- unique(cho4$symbol[cho4$expressed])
  if (length(syms) >= 10) {
    eg <- bitr(syms, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    e <- enrichGO(eg$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
                  pvalueCutoff = 0.1, qvalueCutoff = 0.2, readable = TRUE)
    if (!is.null(e) && nrow(e)) {
      go_out <- as.data.frame(e) %>% arrange(p.adjust) %>% slice_head(n = 20)
      write.csv(go_out, file.path(OUT, "15N_cho4d_GO.csv"), row.names = FALSE)
    }
  }
}

sink(file.path(OUT, "15N_SUMMARY.txt"))
cat("15N early-window annotation\n---\n\n")
cat("Chondrogenic 4 d transient genes (onset 4 d, not resolved later):\n")
print(as.data.frame(summ), row.names = FALSE)
cat("\nHypoxia genes present:", paste(unique(cho4$symbol[cho4$hypoxia]), collapse = ", "), "\n")
if (!is.null(go_out)) {
  cat("\nTop GO BP terms (expressed subset):\n")
  print(as.data.frame(go_out[, c("Description", "GeneRatio", "p.adjust")]), row.names = FALSE)
}
cat("\nOsteogenic 7 d sampling: confirm the interval between the last medium change and the 7 d harvest.\n")
sink()
log_step(STEP, "15N done")
