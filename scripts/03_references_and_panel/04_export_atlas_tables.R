# Export supplementary candidate and temporal atlas tables.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(openxlsx); library(scales); library(ggrepel); library(stringr)
})
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count
STEP <- "15S"; FIG_SUB <- "supplement_metifs"
OUT <- file.path(CROSS_DATA, "15S"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme15 <- theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())
LINS <- c("Adi", "Ost", "Cho")
LIN_LAB <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")
LDIR <- c(Adi = "AdipoMSC", Ost = "OstMSC", Cho = "ChoMSC")
COL_LIN <- c(Adipogenic = "#E64B35", Osteogenic = "#4DBBD5", Chondrogenic = "#00A087")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
SYM <- J$SYM; GENES <- J$GENES
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
pool <- list(); kin <- list(); funnel <- list()
for (L in LINS) {
  f <- list.files(file.path(BASE_DIR, LDIR[[L]]), pattern = "^candidate_pool.rds$", recursive = TRUE, full.names = TRUE)
  p <- readRDS(f[which.max(file.mtime(f))])
  pool[[L]] <- as.character(p$candidate_pool)
  funnel[[L]] <- c(masig = p$n_masigpro_interaction, modules = p$n_pool_pre_effect,
                   effect = p$n_pool_post_effect)
  k <- read.csv(file.path(BASE_DIR, LDIR[[L]], "data_cross", "Kinetic_v2_gene_classification.csv"),
                stringsAsFactors = FALSE)
  kin[[L]] <- k
}
cand <- read.csv(file.path(CROSS_DATA, "14B_candidate_statistics.csv"), stringsAsFactors = FALSE)
cs   <- read.csv(file.path(CROSS_DATA, "15R", "15R_candidates_status.csv"), stringsAsFactors = FALSE)
atlas <- read.csv(gzfile(file.path(CROSS_DATA, "15P2", "15P2_marker_atlas.csv.gz")), stringsAsFactors = FALSE)
win  <- read.csv(file.path(CROSS_DATA, "15P2", "15P2_gene_windows.csv"), stringsAsFactors = FALSE)
ov   <- read.csv(file.path(CROSS_DATA, "12B_candidate_pool_hypergeometric.csv"), stringsAsFactors = FALSE)
g402 <- read.csv(file.path(CROSS_DATA, "12G_shared_402_direction.csv"), stringsAsFactors = FALSE)

s4 <- cand %>%
  mutate(lineage = recode(Lineage, Adipogenic = "Adi", Osteogenic = "Ost", Chondrogenic = "Cho")) %>%
  left_join(cs %>% select(lineage, symbol, ensembl_id, onset, last, n_tp, layer,
                          in_shared_core, starts_with("tier1_"), starts_with("margin_"),
                          n_tier1_timepoints),
            by = c("lineage", "Gene" = "symbol")) %>%
  mutate(lineage = factor(lineage, levels = LINS)) %>%
  arrange(lineage, Source, Gene) %>%
  select(lineage, Gene, Source, SelectingAlgorithm,
         Freq_LASSO, Freq_RF, Freq_SVM, Degree, CentralityTopN,
         log2FC_4d, padj_4d, log2FC_7d, padj_7d, log2FC_14d, padj_14d, log2FC_21d, padj_21d,
         MeanTPM_induced, MeanTPM_control,
         ensembl_id, onset, last, n_tp, layer, in_shared_core,
         tier1_4d, tier1_7d, tier1_14d, tier1_21d, n_tier1_timepoints,
         margin_4d, margin_7d, margin_14d, margin_21d)
write.csv(s4, file.path(OUT, "15S_TableS4_candidates.csv"), row.names = FALSE)

pool_flag <- bind_rows(lapply(LINS, function(L)
  data.frame(lineage = L, ensembl_id = pool[[L]], in_responsive_set = TRUE, stringsAsFactors = FALSE)))
s5 <- atlas %>%
  left_join(pool_flag, by = c("lineage", "ensembl_id")) %>%
  mutate(in_responsive_set = ifelse(is.na(in_responsive_set), FALSE, in_responsive_set)) %>%
  left_join(win %>% select(lineage, ensembl_id, early, stable, durable),
            by = c("lineage", "ensembl_id")) %>%
  mutate(lineage = factor(lineage, levels = LINS)) %>%
  arrange(lineage, ensembl_id, time) %>%
  select(lineage, ensembl_id, symbol, direction, time,
         own_lfc, did_min, padj, margin, tpm_ind, tpm_ctl, tpm_ok,
         selection_freq_tp, lr_full, layer, tier1,
         in_responsive_set, early, stable, durable, in_core, gc_responsive)
write.csv(s5, file.path(OUT, "15S_TableS5_atlas.csv"), row.names = FALSE)

wb <- createWorkbook()
addWorksheet(wb, "Table S4 candidates")
writeData(wb, "Table S4 candidates", s4)
addWorksheet(wb, "Table S5 atlas")
writeData(wb, "Table S5 atlas", s5)
addWorksheet(wb, "Readme")
writeData(wb, "Readme", data.frame(
  Item = c("Table S4", "Table S5", "Tier 1 definition", "Responsive set"),
  Description = c("37 candidates of the multi-evidence temporal screen (network hubs and sparse-selection genes), with induced log2FC and status in the temporal atlas.",
                  "Lineage-resolving genes at each time point, with responsive-set membership, separation margin, selection frequency and window flags.",
                  "Lineage-resolving, separation margin >= 1 log2 unit, selection frequency >= 0.8 at that time point, TPM >= 10, not shared core or glucocorticoid-responsive.",
                  "High-confidence responsive set from METI-FS (maSigPro + treatment-associated WGCNA module + effect size).")))
freezePane(wb, "Table S4 candidates", firstRow = TRUE)
freezePane(wb, "Table S5 atlas", firstRow = TRUE)
addStyle(wb, "Table S4 candidates", createStyle(textDecoration = "bold"), rows = 1, cols = seq_len(ncol(s4)))
addStyle(wb, "Table S5 atlas", createStyle(textDecoration = "bold"), rows = 1, cols = seq_len(ncol(s5)))
xlsx_path <- file.path(OUT, "15S_TableS4_S5.xlsx")
saveWorkbook(wb, xlsx_path, overwrite = TRUE)

py <- Sys.which("python")
if (nzchar(py)) system2(py, c(file.path(REPO_DIR, "R", "clean_xlsx.py"), xlsx_path))

fun <- bind_rows(lapply(LINS, function(L) data.frame(
  lineage = LIN_LAB[[L]],
  stage = factor(c("Temporal modelling", "Co-expression modules", "Effect size"),
                 levels = c("Temporal modelling", "Co-expression modules", "Effect size")),
  n = as.numeric(funnel[[L]]), stringsAsFactors = FALSE)))
fun$lineage <- factor(fun$lineage, levels = LIN_LAB[LINS])
fun$x <- as.numeric(fun$stage) + c(Adipogenic = -0.10, Osteogenic = 0, Chondrogenic = 0.10)[as.character(fun$lineage)]
cand_n <- s4 %>% count(lineage, Source) %>%
  mutate(lineage = factor(LIN_LAB[as.character(lineage)], levels = LIN_LAB[LINS]))
p2a <- ggplot(fun, aes(x, n, colour = lineage, group = lineage)) +
  geom_line(linewidth = 0.6) + geom_point(size = 2) +
  scale_x_continuous(breaks = 1:3, labels = levels(fun$stage), expand = expansion(add = 0.35)) +
  scale_y_log10(labels = comma, limits = c(3, 20000)) +
  scale_colour_manual(values = COL_LIN, name = NULL) +
  labs(x = NULL, y = "Genes (log10 scale)", title = "Screening funnel") +
  theme15 + theme(legend.position = "top", axis.text.x = element_text(angle = 20, hjust = 1))
p2a <- p2a + labs(subtitle = "Candidates after sparse selection / network hubs: 14 (Adi), 13 (Ost), 10 (Cho)")

kin_long <- bind_rows(lapply(LINS, function(L) {
  k <- kin[[L]]; tb <- as.data.frame(table(k$Macro_Category), stringsAsFactors = FALSE)
  names(tb) <- c("kinetic", "n"); tb$lineage <- LIN_LAB[[L]]; tb
}))
kin_long$lineage <- factor(kin_long$lineage, levels = LIN_LAB[LINS])
kin_long$kinetic <- factor(kin_long$kinetic,
  levels = c("Sustained-Up", "Sustained-Down", "Early-Onset-Up", "Early-Onset-Down",
             "Late-Onset-Up", "Late-Onset-Down"))
KCOL <- c("Sustained-Up" = "#B2182B", "Sustained-Down" = "#2166AC",
          "Early-Onset-Up" = "#EF8A62", "Early-Onset-Down" = "#67A9CF",
          "Late-Onset-Up" = "#FDDBC7", "Late-Onset-Down" = "#D1E5F0")
p2b <- ggplot(kin_long, aes(lineage, n, fill = kinetic)) +
  geom_col(width = 0.68, position = "fill") +
  scale_fill_manual(values = KCOL, name = NULL, drop = TRUE) +
  scale_y_continuous(labels = percent) +
  labs(x = NULL, y = "Fraction of dynamic genes", title = "Kinetic classes") +
  theme15 + theme(legend.position = "right", legend.key.size = unit(0.35, "cm"),
                  legend.text = element_text(size = 6.5))

pair <- data.frame(set = c("Adi-Ost", "Adi-Cho", "Ost-Cho"),
                   n = c(910, 751, 539), fold = c(3.0, 2.7, 3.7))
dirn <- as.data.frame(table(g402$category), stringsAsFactors = FALSE); names(dirn) <- c("category", "n")
set_lv <- c("Adi-Ost", "Adi-Cho", "Ost-Cho", "All three")
ovl <- bind_rows(
  data.frame(set = pair$set, n = pair$n, cat = "Pairwise", fold = pair$fold, stringsAsFactors = FALSE),
  data.frame(set = "All three", n = dirn$n, cat = dirn$category, fold = NA, stringsAsFactors = FALSE)
) %>% mutate(set = factor(set, levels = set_lv),
             cat = factor(cat, levels = c("All Up", "All Down", "Mixed", "Pairwise")))
p2c <- ggplot(ovl, aes(set, n, fill = cat)) +
  geom_col(width = 0.66) +
  geom_text(data = subset(ovl, cat == "Pairwise"),
            aes(label = paste0(n, " (", fold, "x)")), vjust = -0.4, size = 2.4, show.legend = FALSE) +
  geom_text(data = subset(ovl, set == "All three"),
            aes(label = ifelse(cat == "Mixed", "", n)), position = position_stack(vjust = 0.5),
            size = 2.2, show.legend = FALSE) +
  annotate("text", x = 4, y = 402, label = "402", vjust = -0.5, size = 2.6) +
  scale_fill_manual(values = c("All Up" = "#E64B35", "All Down" = "#3C5488",
                               "Mixed" = "#737373", "Pairwise" = "#BFBFBF"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "Shared genes", title = "Responsive-set overlap") +
  theme15 + theme(legend.position = "right", legend.key.size = unit(0.3, "cm"),
                  legend.text = element_text(size = 6.5))

core_go <- read.csv(file.path(CROSS_DATA, "12H_shared402_GO_BP_by_direction.csv"), stringsAsFactors = FALSE)
core_kg <- read.csv(file.path(CROSS_DATA, "12H_shared402_KEGG_by_direction.csv"), stringsAsFactors = FALSE)
pick <- bind_rows(
  core_go %>% filter(Direction == "All_Up") %>% slice_min(p.adjust, n = 2) %>% mutate(set = "Core up", term = Description, padj = p.adjust, n = Count),
  core_go %>% filter(Direction == "All_Down") %>% slice_min(p.adjust, n = 2) %>% mutate(set = "Core down", term = Description, padj = p.adjust, n = Count),
  core_kg %>% filter(Direction == "All_Up") %>% slice_min(p.adjust, n = 1) %>% mutate(set = "Core up", term = paste0("KEGG: ", Description), padj = p.adjust, n = Count),
  core_kg %>% filter(Direction == "All_Down") %>% slice_min(p.adjust, n = 1) %>% mutate(set = "Core down", term = paste0("KEGG: ", Description), padj = p.adjust, n = Count)
)
for (L in LINS) {
  f <- file.path(BASE_DIR, LDIR[[L]], "data", "Enrichment_07C_pool_GO_BP.csv")
  if (file.exists(f)) {
    d <- read.csv(f, stringsAsFactors = FALSE)
    pick <- bind_rows(pick, d %>% slice_min(p.adjust, n = 2) %>%
      mutate(set = L, term = Description, padj = p.adjust, n = Count))
  }
}
pick$set <- factor(pick$set, levels = c("Core up", "Core down", LINS))
pick$term <- str_wrap(pick$term, width = 42)
pick <- pick %>% mutate(neglog = -log10(padj))
p2d <- ggplot(pick, aes(set, reorder(term, neglog), size = n, colour = neglog)) +
  geom_point() +
  scale_colour_gradient(low = "#F39B7F", high = "#8B0000", name = "-log10 padj") +
  scale_size_continuous(name = "Genes", range = c(0.6, 3.2)) +
  labs(x = NULL, y = NULL, title = "GO and KEGG enrichment") +
  theme15 + theme(axis.text.y = element_text(size = 6.0), axis.text.x = element_text(size = 6.5))

cand_long <- cand %>%
  mutate(lineage = recode(Lineage, Adipogenic = "Adi", Osteogenic = "Ost", Chondrogenic = "Cho")) %>%
  select(lineage, Gene, Source, log2FC_4d, log2FC_7d, log2FC_14d, log2FC_21d, padj_4d, padj_7d, padj_14d, padj_21d) %>%
  pivot_longer(cols = starts_with("log2FC"), names_to = "time", values_to = "lfc") %>%
  mutate(time = factor(sub("log2FC_", "", time), levels = c("4d", "7d", "14d", "21d")),
         lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]))
mk_heat <- function(L) {
  d <- cand_long %>% filter(lineage == L)
  lv <- d %>% distinct(Gene, Source) %>% arrange(Source, Gene) %>% pull(Gene)
  d$Gene <- factor(d$Gene, levels = rev(lv))
  ggplot(d, aes(time, Gene, fill = pmax(pmin(lfc, 2.5), -2.5))) +
    geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-2.5, 2.5), name = "Induced
log2FC") +
    labs(x = NULL, y = NULL, title = L) +
    theme15 + theme(axis.text.y = element_text(size = 6.4),
                    axis.text.x = element_text(size = 6.5),
                    plot.title = element_text(size = 8, hjust = 0.5))
}
p2e <- (mk_heat("Adipogenic") | mk_heat("Osteogenic") | mk_heat("Chondrogenic")) +
  plot_layout(guides = "collect") & theme(legend.position = "right")

fig2 <- (p2a | p2b) / (p2c | p2d) / wrap_elements(p2e) +
  plot_layout(heights = c(1, 1.05, 1.35)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10))
save_cross_fig(fig2, "Fig2_METIFS_screen", FIG_SUB, width = 8.4, height = 12.4, caption = NULL)
for (nm in c("a", "b", "c", "d", "e")) {
  obj <- get(paste0("p2", nm))
  save_cross_fig(obj, paste0("Fig2", nm), FIG_SUB, width = if (nm %in% c("d", "e")) 7.6 else 5.6,
                 height = if (nm == "e") 4.8 else 3.4, caption = NULL)
}

sink(file.path(OUT, "15S_SUMMARY.txt"))
cat("Supplementary tables and METI-FS summary\n\n")
cat("Funnel:\n"); print(as.data.frame(fun))
cat("\nCandidates by lineage and source:\n"); print(as.data.frame(cand_n))
cat("\nKinetic classes:\n"); print(as.data.frame(kin_long %>% group_by(lineage) %>% mutate(frac = round(n/sum(n),3)) %>% ungroup()))
cat("\nOverlap:\n"); print(pair); print(dirn)
cat("\nTable S4 rows:", nrow(s4), " Table S5 rows:", nrow(s5), "\n")
cat("\nEnrichment terms used in panel d:\n"); print(as.data.frame(pick %>% select(set, term, padj, n)))
sink()
log_step(STEP, "Atlas table export completed")
