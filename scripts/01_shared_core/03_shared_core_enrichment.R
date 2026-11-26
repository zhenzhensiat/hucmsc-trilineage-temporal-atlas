# GO biological process and KEGG enrichment of the 344-gene same-direction shared core.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "config.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(enrichplot)
})

BASE_DIR  <- Sys.getenv("MSC_BASE_DIR", unset = file.path(REPO_DIR, "data"))
CROSS_DIR <- file.path(BASE_DIR, "CrossLineage")
FIG_DIR   <- file.path(CROSS_DIR, "Figure")
DAT_DIR   <- file.path(CROSS_DIR, "data")

theme_bindlab <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95"),
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 2),
      plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = base_size),
      axis.title = element_text(face = "bold")
    )
}

save_cross_fig <- function(gg, name, w = 10, h = 7) {
  out <- file.path(FIG_DIR, paste0(name, ".png"))
  ggsave(out, gg, width = w, height = h, dpi = 300, bg = "white")
  cat("Saved:", out, "\n")
}

shared <- read.csv(file.path(DAT_DIR, "12G_shared_402_direction.csv"),
                   stringsAsFactors = FALSE)
cat("Loaded", nrow(shared), "shared genes\n")
cat("Categories:", table(shared$category), "\n")

gene_map <- bitr(shared$symbol, fromType = "SYMBOL", toType = "ENTREZID",
                 OrgDb = org.Hs.eg.db)
shared_mapped <- merge(shared, gene_map, by.x = "symbol", by.y = "SYMBOL")
cat("Mapped to ENTREZID:", nrow(shared_mapped), "/", nrow(shared), "\n")

genes_down <- shared_mapped$ENTREZID[shared_mapped$category == "All Down"]
genes_up   <- shared_mapped$ENTREZID[shared_mapped$category == "All Up"]
cat("All Down genes with ENTREZID:", length(genes_down), "\n")
cat("All Up genes with ENTREZID:", length(genes_up), "\n")

bg_genes <- unique(shared_mapped$ENTREZID)

cat("\nGO BP enrichment\n")

ego_down <- enrichGO(gene = genes_down,
                     OrgDb = org.Hs.eg.db,
                     ont = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 0.2,
                     readable = TRUE)

ego_up <- enrichGO(gene = genes_up,
                   OrgDb = org.Hs.eg.db,
                   ont = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)

cat("All Down GO BP terms:", nrow(as.data.frame(ego_down)), "\n")
cat("All Up GO BP terms:", nrow(as.data.frame(ego_up)), "\n")

cat("\nKEGG enrichment (local msigdbr)\n")

if (!requireNamespace("msigdbr", quietly = TRUE)) {
  cat("Installing msigdbr...\n")
  install.packages("msigdbr", repos = "https://cran.r-project.org")
}
library(msigdbr)
kegg_gs <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
kegg_term2gene <- kegg_gs[, c("gs_name", "ncbi_gene")]
kegg_term2gene$ncbi_gene <- as.character(kegg_term2gene$ncbi_gene)
kegg_term2name <- unique(kegg_gs[, c("gs_name", "gs_description")])
cat("Local KEGG database:", length(unique(kegg_term2gene$gs_name)), "gene sets\n")

ekegg_down <- enricher(gene = genes_down,
                       TERM2GENE = kegg_term2gene,
                       TERM2NAME = kegg_term2name,
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.2)

ekegg_up <- enricher(gene = genes_up,
                     TERM2GENE = kegg_term2gene,
                     TERM2NAME = kegg_term2name,
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 0.2)

cat("All Down KEGG pathways:", nrow(as.data.frame(ekegg_down)), "\n")
cat("All Up KEGG pathways:", nrow(as.data.frame(ekegg_up)), "\n")

if (nrow(as.data.frame(ego_down)) > 0 || nrow(as.data.frame(ego_up)) > 0) {
  go_down_df <- if(nrow(as.data.frame(ego_down)) > 0) {
    cbind(Direction = "All_Down", as.data.frame(ego_down))
  } else { data.frame() }

  go_up_df <- if(nrow(as.data.frame(ego_up)) > 0) {
    cbind(Direction = "All_Up", as.data.frame(ego_up))
  } else { data.frame() }

  go_combined <- rbind(go_down_df, go_up_df)
  write.csv(go_combined, file.path(DAT_DIR, "12H_shared402_GO_BP_by_direction.csv"),
            row.names = FALSE)
  cat("Saved GO BP CSV\n")
}

if (nrow(as.data.frame(ekegg_down)) > 0 || nrow(as.data.frame(ekegg_up)) > 0) {
  kegg_down_df <- if(nrow(as.data.frame(ekegg_down)) > 0) {
    cbind(Direction = "All_Down", as.data.frame(ekegg_down))
  } else { data.frame() }

  kegg_up_df <- if(nrow(as.data.frame(ekegg_up)) > 0) {
    cbind(Direction = "All_Up", as.data.frame(ekegg_up))
  } else { data.frame() }

  kegg_combined <- rbind(kegg_down_df, kegg_up_df)
  write.csv(kegg_combined, file.path(DAT_DIR, "12H_shared402_KEGG_by_direction.csv"),
            row.names = FALSE)
  cat("Saved KEGG CSV\n")
}

if (nrow(as.data.frame(ego_down)) > 0) {
  g1 <- dotplot(ego_down, showCategory = 15, font.size = 10) +
    ggtitle("402 Shared Genes  -  All Down (192 genes)",
            subtitle = "GO Biological Process") +
    theme_bindlab(11) +
    theme(axis.text.y = element_text(size = 9))
  save_cross_fig(g1, "12H_01_GO_AllDown", w = 9, h = 7)
}

if (nrow(as.data.frame(ego_up)) > 0) {
  g2 <- dotplot(ego_up, showCategory = 15, font.size = 10) +
    ggtitle("402 Shared Genes  -  All Up (152 genes)",
            subtitle = "GO Biological Process") +
    theme_bindlab(11) +
    theme(axis.text.y = element_text(size = 9))
  save_cross_fig(g2, "12H_02_GO_AllUp", w = 9, h = 7)
}

if (nrow(as.data.frame(ekegg_down)) > 0) {
  g3 <- dotplot(ekegg_down, showCategory = 15, font.size = 10) +
    ggtitle("402 Shared Genes  -  All Down (192 genes)",
            subtitle = "KEGG Pathways") +
    theme_bindlab(11) +
    theme(axis.text.y = element_text(size = 9))
  save_cross_fig(g3, "12H_03_KEGG_AllDown", w = 9, h = 7)
}

if (nrow(as.data.frame(ekegg_up)) > 0) {
  g4 <- dotplot(ekegg_up, showCategory = 15, font.size = 10) +
    ggtitle("402 Shared Genes  -  All Up (152 genes)",
            subtitle = "KEGG Pathways") +
    theme_bindlab(11) +
    theme(axis.text.y = element_text(size = 9))
  save_cross_fig(g4, "12H_04_KEGG_AllUp", w = 9, h = 7)
}

cat("\nSummary\n")
cat("All Down 192 genes:\n")
if (nrow(as.data.frame(ego_down)) > 0) {
  cat("  Top 5 GO BP:\n")
  top5 <- head(as.data.frame(ego_down)[, c("Description", "p.adjust", "Count")], 5)
  print(top5)
}
if (nrow(as.data.frame(ekegg_down)) > 0) {
  cat("  Top 5 KEGG:\n")
  top5k <- head(as.data.frame(ekegg_down)[, c("Description", "p.adjust", "Count")], 5)
  print(top5k)
}

cat("\nAll Up 152 genes:\n")
if (nrow(as.data.frame(ego_up)) > 0) {
  cat("  Top 5 GO BP:\n")
  top5u <- head(as.data.frame(ego_up)[, c("Description", "p.adjust", "Count")], 5)
  print(top5u)
}
if (nrow(as.data.frame(ekegg_up)) > 0) {
  cat("  Top 5 KEGG:\n")
  top5ku <- head(as.data.frame(ekegg_up)[, c("Description", "p.adjust", "Count")], 5)
  print(top5ku)
}

cat("\nDone (Down/Up)\n")

cat("\nMixed Direction Genes (58)\n")
mixed_genes <- shared[shared$category == "Mixed", ]
cat("Total Mixed genes:", nrow(mixed_genes), "\n\n")

cat("Pattern breakdown:\n")
print(sort(table(mixed_genes$pattern), decreasing = TRUE))

mixed_out <- mixed_genes[order(mixed_genes$pattern, mixed_genes$meanLFC_Adi),
                         c("symbol", "meanLFC_Adi", "meanLFC_Ost", "meanLFC_Cho", "pattern")]
cat("\nFull Mixed gene list:\n")
print(mixed_out, row.names = FALSE)

write.csv(mixed_out, file.path(DAT_DIR, "12H_shared402_mixed_58_genes.csv"),
          row.names = FALSE)
cat("\nSaved: 12H_shared402_mixed_58_genes.csv\n")

mixed_mapped <- shared_mapped[shared_mapped$category == "Mixed", ]
cat("\nMixed genes mapped to ENTREZID:", nrow(mixed_mapped), "\n")

if (nrow(mixed_mapped) >= 30) {
  cat("Attempting GO BP enrichment for Mixed genes...\n")
  ego_mixed <- enrichGO(gene = mixed_mapped$ENTREZID,
                        OrgDb = org.Hs.eg.db,
                        ont = "BP",
                        pAdjustMethod = "BH",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.2,
                        readable = TRUE)
  n_mixed_go <- nrow(as.data.frame(ego_mixed))
  cat("Mixed GO BP terms:", n_mixed_go, "\n")

  if (n_mixed_go > 0) {
    g5 <- dotplot(ego_mixed, showCategory = 15, font.size = 10) +
      ggtitle("402 Shared Genes  -  Mixed Direction (58 genes)",
              subtitle = "GO Biological Process  -  Lineage Divergence Points") +
      theme_bindlab(11) +
      theme(axis.text.y = element_text(size = 9))
    save_cross_fig(g5, "12H_05_GO_Mixed", w = 9, h = 7)
  } else {
    cat("No significant GO terms for Mixed genes (expected with n=58)\n")
  }

  ekegg_mixed <- enricher(gene = mixed_mapped$ENTREZID,
                          TERM2GENE = kegg_term2gene,
                          TERM2NAME = kegg_term2name,
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.2)
  n_mixed_kegg <- nrow(as.data.frame(ekegg_mixed))
  cat("Mixed KEGG pathways:", n_mixed_kegg, "\n")

  if (n_mixed_kegg > 0) {
    g6 <- dotplot(ekegg_mixed, showCategory = 15, font.size = 10) +
      ggtitle("402 Shared Genes  -  Mixed Direction (58 genes)",
              subtitle = "KEGG Pathways  -  Lineage Divergence Points") +
      theme_bindlab(11) +
      theme(axis.text.y = element_text(size = 9))
    save_cross_fig(g6, "12H_06_KEGG_Mixed", w = 9, h = 7)
  } else {
    cat("No significant KEGG pathways for Mixed genes (expected with n=58)\n")
  }
} else {
  cat("Too few mapped genes for enrichment analysis, skipping.\n")
}

cat("\nAll Done\n")
