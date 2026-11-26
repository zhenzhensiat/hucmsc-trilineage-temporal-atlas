# First-induction onset of canonical markers and culture-time drift in uninduced controls.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(DESeq2) })
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15L"; FIG_SUB <- "15L_TimeCourse"
OUT <- file.path(CROSS_DATA, "15L"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")
LIN_COL <- c(Adi = "#E64B35", Ost = "#4DBBD5", Cho = "#00A087")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
lr_long <- J$lr_long; dds <- J$dds; cd <- J$coldata
lr_long$time <- factor(as.character(lr_long$time), levels = TPS)
lr_long$lineage <- factor(as.character(lr_long$lineage), levels = LINS)
core_ids <- c(J$core_up, J$core_down)

canon <- read.csv(file.path(CROSS_DATA, "15A", "15A_canonical_marker_resolving_status.csv"), stringsAsFactors = FALSE)
own <- lr_long %>% filter(own_sig, own_lfc > 0) %>%
  mutate(tp = as.integer(factor(time, levels = TPS)))
canon_on <- canon %>% select(marker, target, verdict) %>%
  rowwise() %>%
  mutate(first_own = {
    x <- own %>% filter(symbol == marker, lineage == target) %>% arrange(tp)
    if (nrow(x)) as.character(TPS[min(x$tp)]) else NA_character_
  }) %>% ungroup()
canon_lfc <- own %>% filter(symbol %in% canon$marker) %>%
  group_by(symbol, lineage) %>% slice_min(tp, n = 1, with_ties = FALSE) %>%
  transmute(symbol, lineage, first_tp = TPS[tp], lfc_first = own_lfc, tpm_first = NA_real_)
canon_on <- canon_on %>% left_join(canon_lfc, by = c("marker" = "symbol", "target" = "lineage")) %>%
  mutate(first_own = coalesce(first_own, first_tp)) %>% select(-first_tp)
write.csv(canon_on, file.path(OUT, "15L_canonical_onset.csv"), row.names = FALSE)

canon_counts <- canon_on %>% filter(!is.na(first_own)) %>% group_by(target, first_own) %>%
  summarise(n = n(), .groups = "drop") %>% mutate(first_own = factor(first_own, levels = TPS))
write.csv(canon_counts, file.path(OUT, "15L_canonical_onset_counts.csv"), row.names = FALSE)

pA <- ggplot(canon_on %>% filter(!is.na(first_own)),
             aes(factor(first_own, levels = TPS), reorder(marker, as.integer(factor(first_own, levels = TPS))),
                 colour = target)) +
  geom_point(size = 2) + facet_wrap(~ target, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = LIN_COL) +
  labs(x = "First time point induced vs time-matched control", y = NULL, colour = NULL) +
  theme15 + theme(legend.position = "none", axis.text.y = element_text(size = 7))
save_cross_fig(pA, "15L_canonical_onset", FIG_SUB, width = 8, height = 5.2)

res_sig <- function(ind, ctl) {
  r <- results(dds, contrast = c("group", ind, ctl), alpha = 0.05)
  data.frame(ensembl_id = rownames(r), lfc = r$log2FoldChange, padj = r$padj,
             stringsAsFactors = FALSE) %>%
    mutate(sig = !is.na(padj) & padj < 0.05 & abs(lfc) > 1)
}
drift_rows <- list(); drift_genes <- list()
for (L in LINS) for (tp in c("7d", "14d", "21d")) {
  d <- res_sig(paste(L, "Control", tp, sep = "_"), paste(L, "Control", "4d", sep = "_"))
  lr_t <- lr_long %>% filter(lineage == L, time == tp) %>%
    transmute(ensembl_id, LR_did, symbol)
  d <- d %>% left_join(lr_t, by = "ensembl_id")
  drift_rows[[paste(L, tp)]] <- data.frame(
    lineage = L, time = tp, n_drift = sum(d$sig),
    n_up = sum(d$sig & d$lfc > 0), n_down = sum(d$sig & d$lfc < 0),
    n_drift_resolving = sum(d$sig & d$LR_did %in% TRUE),
    n_drift_core = sum(d$sig & d$ensembl_id %in% core_ids),
    stringsAsFactors = FALSE)
  drift_genes[[paste(L, tp)]] <- d %>% filter(sig) %>% arrange(desc(abs(lfc))) %>%
    slice_head(n = 50) %>% mutate(lineage = L, time = tp) %>%
    select(lineage, time, ensembl_id, symbol, lfc, padj, LR_did)
}
drift_sum <- bind_rows(drift_rows) %>% mutate(time = factor(time, levels = TPS))
write.csv(drift_sum, file.path(OUT, "15L_control_drift_summary.csv"), row.names = FALSE)
write.csv(bind_rows(drift_genes), file.path(OUT, "15L_control_drift_top50.csv"), row.names = FALSE)

pB <- ggplot(drift_sum, aes(time, n_drift, fill = lineage)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = LIN_COL) +
  labs(x = NULL, y = "Genes changed vs 4 d", fill = NULL) + theme15 +
  theme(legend.position = "top")
save_cross_fig(pB, "15L_control_drift", FIG_SUB, width = 5.4, height = 3.2)

core_up <- data.frame(ensembl_id = J$core_up, stringsAsFactors = FALSE)
core_on <- lr_long %>% filter(own_sig, ensembl_id %in% core_up$ensembl_id) %>%
  mutate(tp = as.integer(factor(time, levels = TPS))) %>%
  group_by(lineage, ensembl_id) %>% summarise(tp = min(tp), .groups = "drop") %>%
  group_by(lineage) %>% summarise(n = n(), median_onset = TPS[ceiling(median(tp))],
                                  frac_at_4d = mean(tp == 1), .groups = "drop")
write.csv(core_on, file.path(OUT, "15L_core_up_onset.csv"), row.names = FALSE)

sink(file.path(OUT, "15L_SUMMARY.txt"))
cat("15L canonical onset and control drift\n---\n\n")
cat("Canonical markers with a first induced time point:\n")
print(as.data.frame(canon_counts), row.names = FALSE)
cat("\nCanonical onset table:\n"); print(as.data.frame(canon_on), row.names = FALSE)
cat("\nControl drift (vs 4 d):\n"); print(as.data.frame(drift_sum), row.names = FALSE)
cat("\nShared-core up genes at 4 d:\n"); print(as.data.frame(core_on), row.names = FALSE)
sink()
log_step(STEP, "15L done")
