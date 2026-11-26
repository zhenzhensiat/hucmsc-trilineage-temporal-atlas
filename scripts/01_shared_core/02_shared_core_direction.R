# Directional concordance classification of the 402 trilineage overlapping genes.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "config.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

BASE_DIR  <- Sys.getenv("MSC_BASE_DIR", unset = file.path(REPO_DIR, "data"))
CROSS_DIR <- file.path(BASE_DIR, "CrossLineage")
FIG_DIR   <- file.path(CROSS_DIR, "Figure")
DAT_DIR   <- file.path(CROSS_DIR, "data")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(DAT_DIR, showWarnings = FALSE, recursive = TRUE)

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

save_heatmap_fig <- function(ht, name, w = 10, h = 12) {
  out <- file.path(FIG_DIR, paste0(name, ".png"))
  png(out, width = w, height = h, units = "in", res = 300, bg = "white")
  draw(ht)
  dev.off()
  cat("Saved:", out, "\n")
}

shared <- read.csv(file.path(DAT_DIR, "12B_candidate_pool_shared_402_genes.csv"),
                   stringsAsFactors = FALSE)
cat("Loaded", nrow(shared), "shared genes\n")

lfc_cols <- list(
  Adi = c("LFC_4d_Adi", "LFC_7d_Adi", "LFC_14d_Adi", "LFC_21d_Adi"),
  Ost = c("LFC_4d_Ost", "LFC_7d_Ost", "LFC_14d_Ost", "LFC_21d_Ost"),
  Cho = c("LFC_4d_Cho", "LFC_7d_Cho", "LFC_14d_Cho", "LFC_21d_Cho")
)

for (lin in names(lfc_cols)) {
  shared[[paste0("meanLFC_", lin)]] <- rowMeans(shared[, lfc_cols[[lin]]], na.rm = TRUE)
  shared[[paste0("dir_", lin)]] <- ifelse(shared[[paste0("meanLFC_", lin)]] < 0, "Down", "Up")
}

shared$pattern <- paste(shared$dir_Adi, shared$dir_Ost, shared$dir_Cho, sep = "/")

shared$category <- case_when(
  shared$dir_Adi == "Down" & shared$dir_Ost == "Down" & shared$dir_Cho == "Down" ~ "All Down",
  shared$dir_Adi == "Up"   & shared$dir_Ost == "Up"   & shared$dir_Cho == "Up"   ~ "All Up",
  TRUE ~ "Mixed"
)

cat("\nThree-way direction\n")
print(table(shared$category))
cat("\nDetailed pattern\n")
print(sort(table(shared$pattern), decreasing = TRUE))

out_csv <- file.path(DAT_DIR, "12G_shared_402_direction.csv")
write.csv(shared[, c("ensembl_id", "symbol",
                      "meanLFC_Adi", "meanLFC_Ost", "meanLFC_Cho",
                      "dir_Adi", "dir_Ost", "dir_Cho",
                      "pattern", "category")],
          out_csv, row.names = FALSE)
cat("Saved:", out_csv, "\n\n")

cat_summary <- shared %>%
  count(category) %>%
  mutate(pct = n / sum(n) * 100,
         label = sprintf("%d\n(%.1f%%)", n, pct))

cat_summary$category <- factor(cat_summary$category,
                               levels = c("All Down", "All Up", "Mixed"))

cols <- c("All Down" = "#5B8DB8", "All Up" = "#D96459", "Mixed" = "#BBBBBB")

g1 <- ggplot(cat_summary, aes(x = category, y = n, fill = category)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), vjust = -0.3, size = 4.5, fontface = "bold") +
  scale_fill_manual(values = cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(
    title = "402 Shared Genes: Three-way Direction Pattern",
    subtitle = "Concordant: 344/402 (85.6%) | Down-biased: 192 > 152",
    x = NULL,
    y = "Number of genes"
  ) +
  theme_bindlab(14)

save_cross_fig(g1, "12G_01_direction_summary", w = 7, h = 6)

mat <- as.matrix(shared[, c("meanLFC_Adi", "meanLFC_Ost", "meanLFC_Cho")])
colnames(mat) <- c("Adipogenic", "Osteogenic", "Chondrogenic")
rownames(mat) <- shared$symbol

shared$mean_all <- rowMeans(mat)
ord <- order(factor(shared$category, levels = c("All Down", "Mixed", "All Up")),
             shared$mean_all)
mat <- mat[ord, ]

mat_cap <- pmin(pmax(mat, -5), 5)

cat_ordered <- shared$category[ord]
row_anno <- rowAnnotation(
  Direction = cat_ordered,
  col = list(Direction = c("All Down" = "#5B8DB8", "All Up" = "#D96459", "Mixed" = "#BBBBBB")),
  show_legend = TRUE,
  show_annotation_name = FALSE,
  width = unit(5, "mm")
)

col_fun <- colorRamp2(c(-5, 0, 5), c("#2166AC", "white", "#B2182B"))

ht <- Heatmap(mat_cap,
              name = "Mean LFC",
              col = col_fun,
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              show_row_names = FALSE,
              column_names_rot = 45,
              column_names_side = "bottom",
              left_annotation = row_anno,
              column_title = "402 Shared Genes: Mean LFC Heatmap",
              column_title_gp = gpar(fontsize = 14, fontface = "bold"),
              heatmap_legend_param = list(
                title = "Mean LFC",
                title_gp = gpar(fontsize = 10),
                labels_gp = gpar(fontsize = 9),
                legend_height = unit(4, "cm")
              ),
              row_split = factor(cat_ordered, levels = c("All Down", "Mixed", "All Up")),
              row_title_gp = gpar(fontsize = 11, fontface = "bold"),
              row_gap = unit(2, "mm"),
              border = TRUE,
              width = unit(7, "cm")
)

save_heatmap_fig(ht, "12G_02_direction_heatmap", w = 7, h = 10)

cat("\nDone\n")
cat("Figures: 12G_01_direction_summary.png, 12G_02_direction_heatmap.png\n")
cat("Data: 12G_shared_402_direction.csv\n")
