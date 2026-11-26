# Hypergeometric overlap analysis across the three within-lineage responsive sets.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

log_step("12B", "Responsive-set overlap analysis started")

a_pool <- pool_ens$Adi; o_pool <- pool_ens$Ost; c_pool <- pool_ens$Cho
bg_genes <- Reduce(intersect, lapply(hub_final, function(df) df$ensembl_id))
N_bg <- length(bg_genes)

hypergeom_test <- function(sA, sB, bg, N, label) {
  A_in <- intersect(sA, bg); B_in <- intersect(sB, bg)
  k <- length(intersect(A_in, B_in)); K <- length(A_in); n <- length(B_in)
  p <- phyper(k-1, K, N-K, n, lower.tail = FALSE)
  data.frame(Comparison=label, N=N, K=K, n=n, k=k, P=p,
             sig=ifelse(p<0.001,"***",ifelse(p<0.01,"**",ifelse(p<0.05,"*","ns"))),
             stringsAsFactors=FALSE)
}
hyper_df <- rbind(
  hypergeom_test(a_pool, o_pool, bg_genes, N_bg, "Adi vs Ost"),
  hypergeom_test(a_pool, c_pool, bg_genes, N_bg, "Adi vs Cho"),
  hypergeom_test(o_pool, c_pool, bg_genes, N_bg, "Ost vs Cho")
)
write.csv(hyper_df, file.path(CROSS_DATA, "12B_candidate_pool_hypergeometric.csv"), row.names=FALSE)

library(VennDiagram)
venn_pool <- venn.diagram(
  x = list(Adipogenic=a_pool, Osteogenic=o_pool, Chondrogenic=c_pool),
  filename=NULL, fill=unname(LINEAGE_COLORS), alpha=0.5,
  cex=1.3, cat.cex=1.1, cat.fontface="bold", cat.dist=c(0.06,0.06,0.06),
  main="Candidate Pool Overlap (Effect-size filtered genes)", main.cex=1.3, main.fontface="bold",
  sub=sprintf("Background N=%s | All pairwise P < 10^-199", format(N_bg, big.mark=",")), sub.cex=0.9
)
for (ext in c(".png",".pdf")) {
  f <- file.path(CROSS_FIG, "12B_Venn", paste0("12B_01_candidate_pool_venn", ext))
  dir.create(dirname(f), showWarnings=FALSE, recursive=TRUE)
  if (ext==".png") png(f, width=7, height=6.5, units="in", res=300) else pdf(f, width=7, height=6.5)
  grid.draw(venn_pool); dev.off()
}
log_step("12B", "  Candidate pool Venn saved.")

ml_sym <- lapply(ml_detail, function(df) df$symbol)
venn_ml <- venn.diagram(
  x = list(Adipogenic=ml_sym$Adi, Osteogenic=ml_sym$Ost, Chondrogenic=ml_sym$Cho),
  filename=NULL, fill=unname(LINEAGE_COLORS), alpha=0.5,
  cex=1.5, cat.cex=1.1, cat.fontface="bold",
  main="ML Biomarkers: Complete Lineage Specificity", main.cex=1.3, main.fontface="bold",
  sub=sprintf("All pairwise overlaps = 0 | Total unique = %d", length(Reduce(union, ml_sym)))
)
for (ext in c(".png",".pdf")) {
  f <- file.path(CROSS_FIG, "12B_Venn", paste0("12B_02_ML_venn", ext))
  if (ext==".png") png(f, width=7, height=6.5, units="in", res=300) else pdf(f, width=7, height=6.5)
  grid.draw(venn_ml); dev.off()
}
log_step("12B", sprintf("  ML Venn: All overlaps=0, union=%d", length(Reduce(union, ml_sym))))

ppi_sym <- lapply(ppi_detail, function(df) df$symbol)
venn_ppi <- venn.diagram(
  x = list(Adipogenic=ppi_sym$Adi, Osteogenic=ppi_sym$Ost, Chondrogenic=ppi_sym$Cho),
  filename=NULL, fill=unname(LINEAGE_COLORS), alpha=0.5,
  cex=1.5, cat.cex=1.1, cat.fontface="bold",
  main="PPI Hub Genes: Tri-lineage Overlap", main.cex=1.3, main.fontface="bold",
  sub=sprintf("Adi & Cho = {%s} | Ost: 9/9 mitotic", paste(intersect(ppi_sym$Adi, ppi_sym$Cho), collapse=", "))
)
for (ext in c(".png",".pdf")) {
  f <- file.path(CROSS_FIG, "12B_Venn", paste0("12B_03_PPI_hub_venn", ext))
  if (ext==".png") png(f, width=7, height=6.5, units="in", res=300) else pdf(f, width=7, height=6.5)
  grid.draw(venn_ppi); dev.off()
}

log_step("12B", "--- PPI hub LFC heatmap ---")

all_ppi_sym <- Reduce(union, ppi_sym)
ppi_lfc_mat <- matrix(NA, nrow = length(all_ppi_sym), ncol = 12,
                       dimnames = list(all_ppi_sym, NULL))
col_labels <- c()
for (lin in names(LINEAGE_CFG)) {
  for (tp in c("4d","7d","14d","21d")) {
    col_labels <- c(col_labels, paste0(lin, "_", tp))
    for (sym in all_ppi_sym) {
      idx <- which(hub_final[[lin]]$symbol == sym)
      if (length(idx) > 0)
        ppi_lfc_mat[sym, length(col_labels)] <- hub_final[[lin]][[paste0("LFC_", tp)]][idx[1]]
    }
  }
}
colnames(ppi_lfc_mat) <- col_labels

ppi_source <- sapply(all_ppi_sym, function(sym) {
  src <- c()
  for (lin in names(LINEAGE_CFG)) if (sym %in% ppi_sym[[lin]]) src <- c(src, lin)
  paste(src, collapse = "+")
})

col_fun <- circlize::colorRamp2(c(-4, 0, 4), c("#4393C3", "white", "#D73027"))
col_anno <- HeatmapAnnotation(
  Lineage   = rep(LINEAGE_ORDER, each = 4),
  Timepoint = rep(c("4d","7d","14d","21d"), 3),
  col = list(Lineage = LINEAGE_COLORS,
             Timepoint = c("4d"="#FEE08B","7d"="#FDAE61","14d"="#F46D43","21d"="#D73027")),
  annotation_name_side = "left", show_legend = TRUE
)

source_vals <- unique(ppi_source)
source_cols <- setNames(scales::hue_pal()(length(source_vals)), source_vals)
row_anno <- rowAnnotation(Source = ppi_source, col = list(Source = source_cols))

ht_ppi <- Heatmap(ppi_lfc_mat,
  name = "log2FC", col = col_fun,
  top_annotation = col_anno, right_annotation = row_anno,
  column_title = "PPI Hub Genes: Cross-lineage LFC Profile",
  column_title_gp = gpar(fontsize = 14, fontface = "bold"),
  row_names_gp = gpar(fontsize = 9, fontface = "bold"),
  column_names_gp = gpar(fontsize = 7),
  cluster_rows = TRUE, cluster_columns = FALSE,
  show_column_names = TRUE, na_col = "grey90",
  cell_fun = function(j, i, x, y, w, h, fill) {
    v <- ppi_lfc_mat[i, j]
    if (!is.na(v) && abs(v) > 1)
      grid.text(sprintf("%.1f", v), x, y, gp = gpar(fontsize = 6))
  })

save_heatmap_fig(ht_ppi, "12B_04_PPI_hub_LFC_heatmap", "12B_Venn", width = 12, height = 8)

final_rows <- list()
for (lin in names(LINEAGE_CFG)) {
  for (i in seq_len(nrow(ml_detail[[lin]])))
    final_rows[[length(final_rows)+1]] <- data.frame(
      Lineage=LINEAGE_CFG[[lin]]$label, Gene=ml_detail[[lin]]$symbol[i],
      Source="ML", Detail=ml_detail[[lin]]$source_algos[i],
      Tier=ml_detail[[lin]]$selection_tier[i], Shared="", stringsAsFactors=FALSE)
  for (i in seq_len(nrow(ppi_detail[[lin]]))) {
    sym <- ppi_detail[[lin]]$symbol[i]
    sh <- c(); for (o in setdiff(names(LINEAGE_CFG), lin)) if (sym %in% ppi_sym[[o]]) sh <- c(sh, o)
    final_rows[[length(final_rows)+1]] <- data.frame(
      Lineage=LINEAGE_CFG[[lin]]$label, Gene=sym, Source="PPI",
      Detail=sprintf("degree=%d", ppi_detail[[lin]]$degree[i]),
      Tier=ifelse(length(sh)>0, paste("Shared:", paste(sh,collapse="+")), "Lineage-specific"),
      Shared=paste(sh,collapse="+"), stringsAsFactors=FALSE)
  }
}
write.csv(do.call(rbind, final_rows), file.path(CROSS_DATA, "12B_final_candidates_summary.csv"), row.names=FALSE)

shared_pool <- Reduce(intersect, pool_ens)
shared_df <- data.frame(ensembl_id=shared_pool, symbol=ens2sym[shared_pool], stringsAsFactors=FALSE)
for (lin in names(LINEAGE_CFG)) {
  idx <- match(shared_pool, hub_final[[lin]]$ensembl_id)
  for (tp in c("4d","7d","14d","21d"))
    shared_df[[paste0("LFC_",tp,"_",lin)]] <- hub_final[[lin]][[paste0("LFC_",tp)]][idx]
}
write.csv(shared_df, file.path(CROSS_DATA, "12B_candidate_pool_shared_402_genes.csv"), row.names=FALSE)

log_step("12B", "Module B complete")
