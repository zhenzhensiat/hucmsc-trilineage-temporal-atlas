# Onset timing, gene turnover, single-time-point capture, baseline effects, and 7-day Ost GO.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(DESeq2); library(patchwork)
})
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15K"; FIG_SUB <- "15K_TimeCourse"
OUT <- file.path(CROSS_DATA, "15K"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")
LIN_COL <- c(Adi = "#E64B35", Ost = "#4DBBD5", Cho = "#00A087")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
lr_long <- J$lr_long
lr_gene <- J$lr_gene
cd <- J$coldata; tpm <- J$tpm; SYM <- J$SYM; GENES <- J$GENES
core_ids <- c(J$core_up, J$core_down)
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
lr_long$time <- factor(as.character(lr_long$time), levels = TPS)
lr_long$lineage <- factor(as.character(lr_long$lineage), levels = LINS)

lr <- lr_long %>% filter(LR_did) %>%
  mutate(tp = as.integer(factor(time, levels = TPS))) %>%
  arrange(lineage, ensembl_id, tp)
onset_tbl <- lr %>% group_by(lineage, ensembl_id) %>%
  summarise(onset_tp = min(tp), last_tp = max(tp), n_tp = n(),
            symbol = dplyr::first(symbol),
            dir_onset = dplyr::first(direction),
            dir_last = dplyr::last(direction),
            n_dirs_lr = dplyr::n_distinct(direction),
            .groups = "drop") %>%
  mutate(onset = TPS[onset_tp], last = TPS[last_tp],
         dir_consistent = (n_dirs_lr == 1L),
         stratum = case_when(
           onset_tp >= 3 ~ "late (14-21 d)",
           last_tp == 4 & dir_last == dir_onset ~ "early, persistent",
           TRUE ~ "early, transient"))

first_eff <- lr %>% group_by(lineage, ensembl_id) %>% slice_min(tp, n = 1, with_ties = FALSE) %>%
  transmute(lineage, ensembl_id, direction, own_lfc_onset = own_lfc, did_onset = did_min,
            padj_onset = own_padj)
onset_tbl <- onset_tbl %>% left_join(first_eff, by = c("lineage", "ensembl_id"))

tpm_ind <- sapply(seq_len(nrow(onset_tbl)), function(i) {
  g <- onset_tbl$ensembl_id[i]; L <- onset_tbl$lineage[i]; tp <- onset_tbl$onset[i]
  idx <- which(cd$Lineage == L & cd$Treatment == "Induced" & cd$Time == tp)
  if (!length(idx) || !g %in% rownames(tpm)) return(NA_real_)
  mean(tpm[g, idx], na.rm = TRUE)
})
onset_tbl$TPM_onset <- tpm_ind
onset_tbl$in_shared_core <- onset_tbl$ensembl_id %in% core_ids
write.csv(onset_tbl, file.path(OUT, "15K_onset_by_gene.csv"), row.names = FALSE)

onset_counts <- onset_tbl %>% group_by(lineage, onset, stratum) %>% summarise(n = n(), .groups = "drop")
write.csv(onset_counts, file.path(OUT, "15K_onset_counts.csv"), row.names = FALSE)
strata_counts <- onset_tbl %>% group_by(lineage, stratum) %>% summarise(n = n(), .groups = "drop") %>%
  group_by(lineage) %>% mutate(frac = n / sum(n)) %>% ungroup()
write.csv(strata_counts, file.path(OUT, "15K_strata_counts.csv"), row.names = FALSE)

lr_wide <- lr_long %>% filter(LR_did) %>% distinct(lineage, ensembl_id, time) %>%
  mutate(present = TRUE) %>%
  complete(nesting(lineage, ensembl_id), time = TPS, fill = list(present = FALSE)) %>%
  mutate(time = factor(time, levels = TPS))
flow <- lr_wide %>% arrange(lineage, ensembl_id, time) %>%
  group_by(lineage, ensembl_id) %>%
  mutate(prev = lag(present, default = FALSE)) %>% ungroup() %>%
  group_by(lineage, time) %>%
  summarise(n_new_or_returning = sum(present & !prev), n_retained = sum(present & prev),
            n_lost = sum(!present & prev), n_present = sum(present), .groups = "drop") %>%
  mutate(time = factor(time, levels = TPS)) %>% arrange(lineage, time)
cum <- lr_wide %>% filter(present) %>% arrange(lineage, time) %>%
  group_by(lineage) %>%
  mutate(first_seen = !duplicated(ensembl_id)) %>% group_by(lineage, time) %>%
  summarise(n_first = sum(first_seen), .groups = "drop") %>%
  group_by(lineage) %>% mutate(cumulative = cumsum(n_first)) %>% ungroup()
write.csv(flow, file.path(OUT, "15K_new_retained_lost.csv"), row.names = FALSE)
write.csv(cum, file.path(OUT, "15K_cumulative_LR.csv"), row.names = FALSE)

sf_f <- file.path(CROSS_DATA, "15F", "15F_selection_frequency.csv.gz")
stab <- NULL
if (file.exists(sf_f)) {
  sf <- read.csv(gzfile(sf_f), stringsAsFactors = FALSE)
  sf_min <- sf %>% group_by(ensembl_id, lineage) %>%
    summarise(selection_freq = max(selection_freq, na.rm = TRUE), .groups = "drop")
  stab <- onset_tbl %>% inner_join(sf_min, by = c("ensembl_id", "lineage"))
  stab_sum <- stab %>% group_by(lineage, stratum) %>%
    summarise(n = n(), median_freq = median(selection_freq, na.rm = TRUE),
              frac_ge_0.8 = mean(selection_freq >= 0.8, na.rm = TRUE), .groups = "drop")
  write.csv(stab_sum, file.path(OUT, "15K_stratum_stability.csv"), row.names = FALSE)
}

robust <- lr_gene %>% filter(robust) %>% select(ensembl_id, lineage, symbol, dir_LR)
cap <- bind_rows(lapply(LINS, function(L) {
  rb <- robust %>% filter(lineage == L)
  bind_rows(lapply(TPS, function(tp) {
    hit <- lr_long %>% filter(lineage == L, time == tp, LR_did) %>% pull(ensembl_id)
    data.frame(lineage = L, time = tp, n_robust = nrow(rb),
               n_captured = sum(rb$ensembl_id %in% hit),
               frac = mean(rb$ensembl_id %in% hit), stringsAsFactors = FALSE)
  }))
}))
write.csv(cap, file.path(OUT, "15K_single_timepoint_capture.csv"), row.names = FALSE)

dds <- J$dds
res_sig <- function(ind, ctl) {
  r <- results(dds, contrast = c("group", ind, ctl), alpha = 0.05)
  data.frame(ensembl_id = rownames(r), lfc = r$log2FoldChange, padj = r$padj,
             stringsAsFactors = FALSE) %>%
    mutate(sig = !is.na(padj) & padj < 0.05 & abs(lfc) > 1)
}
naive_rows <- list()
for (L in LINS) for (tp in c("7d", "14d", "21d")) {
  own <- res_sig(paste(L, "Induced", tp, sep = "_"), paste(L, "Control", tp, sep = "_")) %>%
    transmute(ensembl_id, lfc_own = lfc, sig_own = sig)
  naive <- res_sig(paste(L, "Induced", tp, sep = "_"), paste(L, "Control", "4d", sep = "_")) %>%
    transmute(ensembl_id, lfc_naive = lfc, sig_naive = sig)
  drift <- res_sig(paste(L, "Control", tp, sep = "_"), paste(L, "Control", "4d", sep = "_")) %>%
    transmute(ensembl_id, lfc_drift = lfc, sig_drift = sig)
  df <- own %>% full_join(naive, by = "ensembl_id") %>% full_join(drift, by = "ensembl_id") %>%
    mutate(across(c(sig_own, sig_naive, sig_drift), ~replace_na(.x, FALSE)))
  lr_t <- lr_long %>% filter(lineage == L, time == tp) %>% select(ensembl_id, LR_did)
  df <- df %>% left_join(lr_t, by = "ensembl_id")
  naive_only <- df$sig_naive & !df$sig_own
  own_only <- df$sig_own & !df$sig_naive
  naive_rows[[paste(L, tp)]] <- data.frame(
    lineage = L, time = tp,
    n_own = sum(df$sig_own), n_naive = sum(df$sig_naive),
    n_naive_only = sum(naive_only),
    n_naive_only_drift = sum(naive_only & df$sig_drift),
    n_own_only = sum(own_only),
    n_own_only_drift = sum(own_only & df$sig_drift),
    cor_naive_drift = suppressWarnings(cor(df$lfc_naive, df$lfc_drift, use = "complete.obs")),
    stringsAsFactors = FALSE)
  if (tp == "21d") write.csv(df, file.path(OUT, sprintf("15K_naive_vs_matched_genes_%s_21d.csv", L)), row.names = FALSE)
}
naive_sum <- bind_rows(naive_rows) %>% mutate(time = factor(time, levels = TPS))
write.csv(naive_sum, file.path(OUT, "15K_naive_baseline_summary.csv"), row.names = FALSE)

IND_GENES <- c("FKBP5", "ZBTB16", "PER1", "TSC22D3")
ens_of <- function(s) names(SYM)[match(s, SYM)]
ic_rows <- list()
for (g in IND_GENES) {
  e <- ens_of(g); if (is.na(e) || !e %in% GENES) next
  for (L in LINS) for (tp in TPS) {
    ii <- which(cd$Lineage == L & cd$Treatment == "Induced" & cd$Time == tp)
    cc <- which(cd$Lineage == L & cd$Treatment == "Control" & cd$Time == tp)
    ic_rows[[paste(g, L, tp)]] <- data.frame(
      symbol = g, lineage = L, time = tp,
      lfc = log2((mean(tpm[e, ii]) + 0.1) / (mean(tpm[e, cc]) + 0.1)),
      tpm_ind = mean(tpm[e, ii]), stringsAsFactors = FALSE)
  }
}
ic <- bind_rows(ic_rows) %>% mutate(time = factor(time, levels = TPS),
                                    lineage = factor(lineage, levels = LINS))
write.csv(ic, file.path(OUT, "15K_induction_control_timing.csv"), row.names = FALSE)

trans <- lr_long %>% filter(lineage == "Ost") %>%
  group_by(ensembl_id) %>%
  mutate(is7 = any(time == "7d" & LR_did), later = any(time %in% c("14d", "21d") & LR_did)) %>%
  ungroup() %>% filter(is7, !later) %>%
  filter(time == "7d") %>% arrange(desc(abs(did_min)))
idx7_ind <- which(cd$Lineage == "Ost" & cd$Treatment == "Induced" & cd$Time == "7d")
idx7_ctl <- which(cd$Lineage == "Ost" & cd$Treatment == "Control" & cd$Time == "7d")
tpm7_ind <- rowMeans(tpm[, idx7_ind, drop = FALSE], na.rm = TRUE)
tpm7_ctl <- rowMeans(tpm[, idx7_ctl, drop = FALSE], na.rm = TRUE)
trans_out <- trans %>% transmute(ensembl_id, symbol, direction, own_lfc, did_min, own_padj,
                                 TPM_7d_induced = tpm7_ind[ensembl_id],
                                 TPM_7d_control = tpm7_ctl[ensembl_id],
                                 tpm_ok = ifelse(direction == "Up", TPM_7d_induced >= 10, TPM_7d_control >= 10),
                                 in_shared_core = ensembl_id %in% core_ids)
write.csv(trans_out, file.path(OUT, "15K_ost7d_transient_genes.csv"), row.names = FALSE)
top_trans <- trans_out %>% filter(tpm_ok) %>%
  group_by(direction) %>% slice_max(abs(did_min), n = 20, with_ties = FALSE) %>% ungroup()

go_out <- NULL
if (requireNamespace("clusterProfiler", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })
  go_one <- function(ids, dir) {
    ids <- intersect(unique(ids), GENES)
    if (length(ids) < 10) return(NULL)
    e <- tryCatch(enrichGO(ids, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "BP",
                           universe = GENES, pAdjustMethod = "BH",
                           pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE),
                  error = function(err) NULL)
    if (is.null(e) || !nrow(as.data.frame(e))) return(NULL)
    e <- tryCatch(clusterProfiler::simplify(e, cutoff = 0.6), error = function(err) e)
    as.data.frame(e) %>% arrange(p.adjust) %>% slice_head(n = 15) %>% mutate(direction = dir)
  }
  go_out <- bind_rows(
    go_one(trans_out$ensembl_id[trans_out$direction == "Up" & trans_out$TPM_7d_induced >= 10], "Up"),
    go_one(trans_out$ensembl_id[trans_out$direction == "Down" & trans_out$TPM_7d_control >= 10], "Down"))
  if (!is.null(go_out) && nrow(go_out)) write.csv(go_out, file.path(OUT, "15K_ost7d_transient_GO.csv"), row.names = FALSE)
}

pan_f <- file.path(CROSS_DATA, "15C", "15C_scorecard_panel.csv")
if (file.exists(pan_f)) {
  pan <- read.csv(pan_f, stringsAsFactors = FALSE) %>% filter(module %in% LINS)
  pan_on <- pan %>% select(module, symbol, ensembl_id, sgn) %>%
    left_join(onset_tbl %>% select(lineage, ensembl_id, onset, last, stratum, n_tp),
              by = c("ensembl_id", "module" = "lineage")) %>%
    arrange(module, onset)
  write.csv(pan_on, file.path(OUT, "15K_panel_gene_onset.csv"), row.names = FALSE)
}
t1_f <- file.path(CROSS_DATA, "15C", "15C_tier1_within_lineage_induction.csv")
if (file.exists(t1_f)) {
  t1 <- read.csv(t1_f, stringsAsFactors = FALSE)
  t1_first <- t1 %>% filter(grepl("matched", reference)) %>%
    mutate(time = factor(time, levels = TPS)) %>% arrange(lineage, time) %>%
    group_by(lineage) %>% summarise(first_detectable = as.character(dplyr::first(time[AUC_induced_vs_control >= 0.9])),
                                    .groups = "drop")
  write.csv(t1_first, file.path(OUT, "15K_panel_first_detectable.csv"), row.names = FALSE)
}

sink(file.path(OUT, "15K_SUMMARY.txt"))
cat("Time-resolved analysis summary\n\n")
cat("Onset counts (genes first resolved at each time point):\n")
print(as.data.frame(onset_counts), row.names = FALSE)
cat("\nStrata:\n"); print(as.data.frame(strata_counts), row.names = FALSE)
cat("\nNew / retained / lost:\n"); print(as.data.frame(flow), row.names = FALSE)
cat("\nSingle-time-point capture of robust markers:\n"); print(as.data.frame(cap), row.names = FALSE)
cat("\nDay-4 control vs time-matched control:\n"); print(as.data.frame(naive_sum), row.names = FALSE)
cat("\nInduction-control genes (4d):\n")
print(as.data.frame(ic %>% filter(time == "4d")), row.names = FALSE)
if (!is.null(stab)) { cat("\nStability (15F multi-tp robustness) by stratum:\n"); print(as.data.frame(stab_sum), row.names = FALSE) }
cat("\nOsteogenic 7 d transient genes:", nrow(trans_out), "\n")
print(as.data.frame(trans_out %>% group_by(direction) %>% summarise(n = n(), n_tpm_ok = sum(tpm_ok), .groups = "drop")), row.names = FALSE)
if (!is.null(go_out) && nrow(go_out)) { cat("\nTop GO terms (universe = GENES, padj < 0.05):\n"); print(as.data.frame(go_out[, c("direction","Description","p.adjust","Count")]), row.names = FALSE) }
sink()
log_step(STEP, "Time-resolved analysis completed")
