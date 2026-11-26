# Assemble the composite multi-gene panel and evaluate LOTO and measurement-noise robustness.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})
select <- dplyr::select
filter <- dplyr::filter

STEP    <- "15C"
FIG_SUB <- "15C_ScoreCard"
OUT     <- file.path(CROSS_DATA, "15C")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PARC <- list(
  k_up        = 6,
  k_down      = 2,
  k_exp       = 4,
  k_drift     = 3,
  min_tpm     = 10,
  persist_min = 2,
  exclude_core = TRUE,
  exclude_gc   = TRUE,
  exposure_apriori = c("FKBP5", "ZBTB16", "PER1", "TSC22D3"),
  drift_exclude_induced = TRUE,
  window      = c("14d", "21d"),
  call_tau    = 1,
  noise_sd    = c(0, 0.25, 0.5, 0.75),
  n_sim       = 200,
  k_grid      = 1:10,
  seed        = 20261115,
  min_sel_freq = 0.8,
  exclude_symbols = c("C4B"),
  ref_matched_source = "15B")
set.seed(PARC$seed)

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; SYM <- J$SYM; GENES <- J$GENES
lr_long <- J$lr_long; CANON <- J$CANON; GC_GENES <- J$GC_GENES
core_ids <- c(J$core_up, J$core_down)
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d")
LIN_LABEL <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic", Control = "Control")
LIN_COL   <- c(Adi = "#E64B35", Ost = "#4DBBD5", Cho = "#00A087", Control = "grey50")
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
ens_of <- function(s) names(SYM)[match(s, SYM)]

rec <- read.csv(file.path(CROSS_DATA, "15B", "15B_recommended_refs_by_scope.csv"), stringsAsFactors = FALSE)
REF_POOLED <- unlist(rec[rec$scope == "Pooled_all", c("ens1", "ens2")])
REF_POOLED_TIER <- rec$tier[rec$scope == "Pooled_all"]
REF_MATCHED <- if (identical(PARC$ref_matched_source, "15B")) lapply(LINS, function(L) {
  unlist(rec[rec$scope == paste0("Lineage_", L), c("ens1", "ens2")])
}) else lapply(LINS, function(L) {
  rr <- ref_ranking[[L]]; rr <- rr[order(rr$final_rank), ]; head(rr$ensembl_id, 2)
})
names(REF_MATCHED) <- LINS
REF_GAPDH <- ens_of("GAPDH"); REF_GA <- ens_of(c("GAPDH", "ACTB"))
log_step(STEP, sprintf("Pooled refs: %s (%s)", paste(sym_of(REF_POOLED), collapse = "+"), REF_POOLED_TIER))

truth <- ifelse(cd$Treatment == "Control", "Control", as.character(cd$Lineage))
is_ind <- cd$Treatment == "Induced"

TPMG <- list()
for (L in LINS) for (trt in c("Induced", "Control")) for (tp in TPS) {
  idx <- which(cd$Lineage == L & cd$Treatment == trt & cd$Time == tp)
  TPMG[[paste(L, trt, tp)]] <- rowMeans(tpm[, idx, drop = FALSE])
}
mean_tpm <- function(L, trt, tps) rowMeans(do.call(cbind, lapply(tps, function(tp) TPMG[[paste(L, trt, tp)]])))

rank_candidates <- function(tps_use) {
  need <- min(PARC$persist_min, length(tps_use))
  sub <- lr_long[lr_long$time %in% tps_use, ]
  g <- sub %>% group_by(ensembl_id, symbol, lineage) %>%
    summarise(n_LR = sum(LR_did), n_LRs = sum(LR_strict),
              dirs = paste(unique(direction[LR_did]), collapse = ";"),
              did_score = ifelse(any(LR_did), mean(did_min[LR_did]), NA_real_), .groups = "drop") %>%
    filter(n_LR >= need, dirs %in% c("Up", "Down"))
  ti <- sapply(LINS, function(L) mean_tpm(L, "Induced", tps_use))
  tc <- sapply(LINS, function(L) mean_tpm(L, "Control", tps_use))
  gi <- match(g$ensembl_id, GENES); li <- match(g$lineage, LINS)
  g$TPM_ind_target <- ti[cbind(gi, li)]
  g$TPM_ctl_target <- tc[cbind(gi, li)]
  g <- g %>% filter(!(ensembl_id %in% c(REF_POOLED, unlist(REF_MATCHED))))
  if (PARC$exclude_core) g <- g %>% filter(!ensembl_id %in% core_ids)
  if (PARC$exclude_gc)   g <- g %>% filter(!symbol %in% GC_GENES)
  if (length(PARC$exclude_symbols)) g <- g %>% filter(!symbol %in% PARC$exclude_symbols)
  up <- g %>% filter(dirs == "Up", TPM_ind_target >= PARC$min_tpm) %>%
    group_by(lineage) %>% arrange(desc(n_LRs), desc(did_score), .by_group = TRUE) %>% ungroup()
  dn <- g %>% filter(dirs == "Down", TPM_ctl_target >= PARC$min_tpm) %>%
    group_by(lineage) %>% arrange(desc(n_LRs), desc(did_score), .by_group = TRUE) %>% ungroup()

  ex <- sub %>% group_by(ensembl_id, symbol, time) %>%
    summarise(all_up = n() == 3 & all(own_sig & direction == "Up"), any_LR = any(LR_did),
              min_lfc = min(own_lfc_shr), .groups = "drop") %>%
    group_by(ensembl_id, symbol) %>%
    summarise(n_shared = sum(all_up & !any_LR), score = mean(min_lfc[all_up & !any_LR]), .groups = "drop") %>%
    filter(n_shared >= need)
  tmin <- apply(ti, 1, min)
  ex$TPM_ind_min <- tmin[match(ex$ensembl_id, GENES)]
  ex <- ex %>% filter(TPM_ind_min >= PARC$min_tpm, !(ensembl_id %in% c(REF_POOLED, unlist(REF_MATCHED)))) %>%
    arrange(desc(score))
  list(up = up, down = dn, exposure = ex)
}

day_num <- as.numeric(sub("d", "", as.character(cd$Time)))
lg_all  <- log2(tpm + 0.1)
ctl_idx <- which(cd$Treatment == "Control")
rho_min <- suppressWarnings(apply(sapply(LINS, function(L) {
  ii <- which(cd$Treatment == "Control" & cd$Lineage == L)
  apply(lg_all[, ii], 1, function(v) suppressWarnings(cor(v, day_num[ii], method = "spearman")))
}), 1, min, na.rm = TRUE))
drift_tbl <- data.frame(ensembl_id = GENES, symbol = sym_of(GENES), rho_min_series = rho_min,
                        TPM_ctl = rowMeans(tpm[, ctl_idx]),
                        lfc_21v4 = rowMeans(lg_all[, cd$Treatment == "Control" & cd$Time == "21d"]) -
                                   rowMeans(lg_all[, cd$Treatment == "Control" & cd$Time == "4d"]),
                        stringsAsFactors = FALSE) %>%
  filter(is.finite(rho_min_series), rho_min_series > 0.7, TPM_ctl >= PARC$min_tpm, lfc_21v4 > 0.58) %>%
  arrange(desc(rho_min_series), desc(lfc_21v4))
if (PARC$drift_exclude_induced) {
  induced_any <- unique(lr_long$ensembl_id[lr_long$own_sig])
  n0 <- nrow(drift_tbl)
  drift_tbl <- drift_tbl %>% filter(!ensembl_id %in% induced_any)
  log_step(STEP, sprintf("Drift candidates: %d -> %d after excluding genes induced by any medium", n0, nrow(drift_tbl)))
}

make_panel <- function(rc, k_up = PARC$k_up, k_down = PARC$k_down, k_exp = PARC$k_exp, with_aux = TRUE) {
  pid <- bind_rows(
    rc$up   %>% group_by(lineage) %>% slice_head(n = k_up) %>% ungroup() %>% mutate(sgn = 1),
    rc$down %>% group_by(lineage) %>% slice_head(n = k_down) %>% ungroup() %>% mutate(sgn = -1)) %>%
    transmute(module = lineage, ensembl_id, symbol, sgn, n_LR, n_LRs, did_score, TPM_ind_target, TPM_ctl_target)
  if (!with_aux) return(pid)
  if (length(PARC$exposure_apriori)) {
    ee <- ens_of(PARC$exposure_apriori); ok <- !is.na(ee) & ee %in% GENES
    pex <- data.frame(module = "Exposure", ensembl_id = ee[ok], symbol = PARC$exposure_apriori[ok], sgn = 1,
                      n_LR = NA_integer_, n_LRs = NA_integer_, did_score = NA_real_,
                      TPM_ind_target = NA_real_, TPM_ctl_target = NA_real_, stringsAsFactors = FALSE)
  } else {
    pex <- rc$exposure %>% slice_head(n = k_exp) %>%
      transmute(module = "Exposure", ensembl_id, symbol, sgn = 1, n_LR = NA_integer_, n_LRs = NA_integer_,
                did_score = score, TPM_ind_target = TPM_ind_min, TPM_ctl_target = NA_real_)
  }
  used <- c(pid$ensembl_id, pex$ensembl_id)
  pdr <- drift_tbl %>% filter(!ensembl_id %in% used) %>% slice_head(n = PARC$k_drift) %>%
    transmute(module = "Drift", ensembl_id, symbol, sgn = 1, n_LR = NA, n_LRs = NA, did_score = rho_min_series,
              TPM_ind_target = NA, TPM_ctl_target = TPM_ctl)
  bind_rows(pid, pex, pdr)
}

CANON_QPCR <- list(Adi = c("PPARG", "CEBPA", "FABP4", "ADIPOQ", "LPL", "PLIN1"),
                   Ost = c("RUNX2", "SP7", "ALPL", "BGLAP", "SPP1", "IBSP", "COL1A1"),
                   Cho = c("SOX9", "ACAN", "COL2A1", "COL10A1", "COMP"))
canon_panel <- bind_rows(lapply(LINS, function(L) {
  e <- ens_of(CANON_QPCR[[L]])
  data.frame(module = L, ensembl_id = e, symbol = CANON_QPCR[[L]], sgn = 1, stringsAsFactors = FALSE)
})) %>% filter(!is.na(ensembl_id), ensembl_id %in% GENES)

norm_E <- function(refs = NULL) {
  if (is.null(refs)) return(lg_all)
  refs <- refs[!is.na(refs) & refs %in% GENES]
  if (!length(refs)) stop("No valid reference genes supplied")
  sweep(lg_all, 2, colMeans(lg_all[refs, , drop = FALSE]))
}
to_D <- function(E) {
  D <- E
  for (tp in TPS) {
    cols <- which(cd$Time == tp)
    ctl  <- which(cd$Time == tp & cd$Treatment == "Control")
    D[, cols] <- E[, cols, drop = FALSE] - rowMeans(E[, ctl, drop = FALSE])
  }
  D
}
module_scores <- function(D, panel) {
  mods <- unique(panel$module)
  S <- sapply(mods, function(m) {
    p <- panel[panel$module == m, ]
    colMeans(D[p$ensembl_id, , drop = FALSE] * p$sgn)
  })
  if (is.null(dim(S))) S <- matrix(S, ncol = length(mods), dimnames = list(colnames(D), mods))
  for (L in setdiff(LINS, colnames(S))) {
    S <- cbind(S, NA_real_); colnames(S)[ncol(S)] <- L
  }
  S
}
auc <- function(pos, neg) {
  pos <- pos[!is.na(pos)]; neg <- neg[!is.na(neg)]
  if (!length(pos) || !length(neg)) return(NA_real_)
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}
evaluate <- function(S, idx) {
  S <- S[idx, LINS, drop = FALSE]; tr <- truth[idx]; ind <- tr != "Control"
  mx <- apply(S, 1, function(v) suppressWarnings(max(v, na.rm = TRUE)))
  am <- LINS[apply(S, 1, function(v) { w <- which.max(v); if (length(w)) w else 1L })]
  pred <- ifelse(mx >= PARC$call_tau, am, "Control")
  per <- sapply(LINS, function(L) c(
    AUC_vs_other_lineages = auc(S[ind & tr == L, L], S[ind & tr != L, L]),
    AUC_vs_control        = auc(S[tr == L, L], S[tr == "Control", L]),
    margin = median(S[tr == L, L], na.rm = TRUE) - max(sapply(setdiff(LINS, L), function(M) median(S[tr == M, L], na.rm = TRUE)))))
  cls <- c(LINS, "Control")
  rec <- sapply(cls, function(k) if (any(tr == k)) mean(pred[tr == k] == k) else NA)
  list(per = per, accuracy = mean(pred == tr), balanced_accuracy = mean(rec, na.rm = TRUE),
       identity_accuracy_induced = mean(am[ind] == tr[ind]),
       confusion = table(truth = factor(tr, cls), pred = factor(pred, cls)))
}
flat_eval <- function(ev, label, fold = "all") {
  data.frame(panel = label, fold = fold,
             minAUC_vs_other_lineages = min(ev$per["AUC_vs_other_lineages", ], na.rm = TRUE),
             AUC_Adi = ev$per["AUC_vs_other_lineages", "Adi"], AUC_Ost = ev$per["AUC_vs_other_lineages", "Ost"],
             AUC_Cho = ev$per["AUC_vs_other_lineages", "Cho"],
             minAUC_vs_control = min(ev$per["AUC_vs_control", ], na.rm = TRUE),
             min_margin = min(ev$per["margin", ], na.rm = TRUE),
             accuracy_4class = ev$accuracy, balanced_accuracy = ev$balanced_accuracy,
             identity_accuracy_induced = ev$identity_accuracy_induced)
}

E_variants <- list(pooledRef = norm_E(REF_POOLED), GAPDH = norm_E(REF_GAPDH),
                   GAPDH_ACTB = norm_E(REF_GA), global = norm_E(NULL))
D_variants <- lapply(E_variants, to_D)

rc_all <- rank_candidates(TPS)

SELFREQ_F <- file.path(CROSS_DATA, "15F", "15F_selection_frequency.csv.gz")
if (PARC$min_sel_freq > 0) {
  if (!file.exists(SELFREQ_F))
    stop("15F_selection_frequency.csv.gz not found: run 15F part A first, or set PARC$min_sel_freq <- 0")
  sf <- read.csv(gzfile(SELFREQ_F), stringsAsFactors = FALSE)
  sf <- sf[, c("ensembl_id", "lineage", "selection_freq", "robust_voom_full")]
  sf$robust_voom_full <- as.logical(sf$robust_voom_full)
  stab_filter <- function(x, lab) {
    n0 <- nrow(x)
    x <- x %>% left_join(sf, by = c("ensembl_id", "lineage")) %>%
      filter(!is.na(selection_freq), selection_freq >= PARC$min_sel_freq, robust_voom_full %in% TRUE)
    log_step(STEP, sprintf("  Stability filter (%s): %d -> %d candidates (freq >= %.2f, voom-robust)",
                           lab, n0, nrow(x), PARC$min_sel_freq))
    x
  }
  rc_all$up   <- stab_filter(rc_all$up, "up")
  rc_all$down <- stab_filter(rc_all$down, "down")
}
panel  <- make_panel(rc_all)

if (exists("sf")) {
  sf_min <- sf %>% group_by(ensembl_id) %>% summarise(selection_freq = max(selection_freq, na.rm = TRUE), .groups = "drop")
  panel <- panel %>% left_join(sf_min, by = "ensembl_id") %>%
    mutate(selection_freq = ifelse(module %in% LINS, selection_freq, NA_real_))
}
panel$ref_pooled  <- paste(sym_of(REF_POOLED), collapse = "+")
panel$ref_matched <- vapply(panel$module, function(m) if (m %in% LINS) paste(sym_of(REF_MATCHED[[m]]), collapse = "+") else NA_character_, character(1))
panel$in_shared_core <- panel$ensembl_id %in% core_ids
panel$assay_note <- ifelse(panel$symbol == "C4A", "C4A/C4B paralogs; RT-qPCR assay measures total C4", "")
panel$GC_responsive  <- panel$symbol %in% GC_GENES
panel$hypoxia_3D     <- panel$symbol %in% J$HYPOXIA_3D
write.csv(panel, file.path(OUT, "15C_scorecard_panel.csv"), row.names = FALSE)
log_step(STEP, sprintf("Panel: %s", paste(sprintf("%s=%d", names(table(panel$module)), table(panel$module)), collapse = ", ")))
if (any(table(factor(panel$module[panel$module %in% LINS], levels = LINS)) < 3))
  log_step(STEP, "WARNING: At least one lineage module has fewer than 3 genes")

perf <- list(); scores_out <- list(); conf_out <- list()
VARIANTS <- list(
  "ScoreCard | pooled refs" = list(D = "pooledRef", P = panel),
  "ScoreCard | GAPDH"       = list(D = "GAPDH", P = panel),
  "ScoreCard | global (no ref)" = list(D = "global", P = panel),
  "Canonical | GAPDH+ACTB"  = list(D = "GAPDH_ACTB", P = canon_panel),
  "Canonical | pooled refs" = list(D = "pooledRef", P = canon_panel))
all_idx <- seq_len(nrow(cd))
for (vn in names(VARIANTS)) {
  v <- VARIANTS[[vn]]
  S <- module_scores(D_variants[[v$D]], v$P)
  ev <- evaluate(S, all_idx)
  perf[[vn]] <- flat_eval(ev, vn)
  conf_out[[vn]] <- as.data.frame(ev$confusion) %>% mutate(panel = vn)
  sdf <- as.data.frame(S); sdf$sample <- rownames(cd); sdf$panel <- vn
  scores_out[[vn]] <- sdf
}
perf_df <- bind_rows(perf)
write.csv(perf_df, file.path(OUT, "15C_performance_full.csv"), row.names = FALSE)
write.csv(bind_rows(conf_out), file.path(OUT, "15C_confusion_full.csv"), row.names = FALSE)
scores_df <- bind_rows(scores_out) %>%
  left_join(data.frame(sample = rownames(cd), Lineage = as.character(cd$Lineage), Treatment = as.character(cd$Treatment),
                       Time = as.character(cd$Time), truth = truth), by = "sample")
write.csv(scores_df, file.path(OUT, "15C_sample_scores.csv"), row.names = FALSE)
log_step(STEP, "Full-data performance:"); print(perf_df)

write.csv(rc_all$exposure, file.path(OUT, "15C_exposure_datadriven_candidates.csv"), row.names = FALSE)
win_idx <- which(cd$Time %in% PARC$window)
perf_win <- list()
for (vn in names(VARIANTS)) {
  v <- VARIANTS[[vn]]
  perf_win[[vn]] <- flat_eval(evaluate(module_scores(D_variants[[v$D]], v$P), win_idx), vn,
                              fold = "window 14-21d (in-sample)")
}
for (tt in list(c("14d", "21d"), c("21d", "14d"))) {
  p_t <- make_panel(rank_candidates(tt[1]))
  idx_t <- which(cd$Time == tt[2])
  for (vn in names(VARIANTS)) {
    v <- VARIANTS[[vn]]
    P <- if (grepl("^ScoreCard", vn)) p_t else v$P
    perf_win[[paste(vn, tt[1])]] <- flat_eval(evaluate(module_scores(D_variants[[v$D]], P), idx_t), vn,
                                              fold = sprintf("select %s -> test %s", tt[1], tt[2]))
  }
}
perf_win_df <- bind_rows(perf_win)
write.csv(perf_win_df, file.path(OUT, "15C_performance_window.csv"), row.names = FALSE)
log_step(STEP, "Readout-window performance:"); print(perf_win_df)

loto <- list(); panels_fold <- list()
for (h in TPS) {
  rc_h <- rank_candidates(setdiff(TPS, h))
  p_h  <- make_panel(rc_h)
  panels_fold[[h]] <- p_h %>% mutate(heldout = h)
  idx_h <- which(cd$Time == h)
  for (vn in names(VARIANTS)) {
    v <- VARIANTS[[vn]]
    P <- if (grepl("^ScoreCard", vn)) p_h else v$P
    S <- module_scores(D_variants[[v$D]], P)
    loto[[paste(vn, h)]] <- flat_eval(evaluate(S, idx_h), vn, fold = h)
  }
}
loto_df <- bind_rows(loto)
write.csv(loto_df, file.path(OUT, "15C_performance_LOTO.csv"), row.names = FALSE)
pf <- bind_rows(panels_fold)
write.csv(pf, file.path(OUT, "15C_LOTO_panels.csv"), row.names = FALSE)
jac <- bind_rows(lapply(LINS, function(L) {
  sets <- lapply(TPS, function(h) pf$ensembl_id[pf$heldout == h & pf$module == L])
  full <- panel$ensembl_id[panel$module == L]
  data.frame(module = L, heldout = TPS,
             jaccard_vs_full = sapply(sets, function(s) length(intersect(s, full)) / max(1, length(union(s, full)))))
}))
write.csv(jac, file.path(OUT, "15C_LOTO_panel_stability.csv"), row.names = FALSE)
log_step(STEP, "LOTO (mean over held-out time points):")
print(loto_df %>% group_by(panel) %>% summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE))))

ks <- list()
for (h in TPS) {
  rc_h <- rank_candidates(setdiff(TPS, h)); idx_h <- which(cd$Time == h)
  for (k in PARC$k_grid) {
    p_k <- make_panel(rc_h, k_up = k, k_down = 0, with_aux = FALSE)
    if (!all(LINS %in% p_k$module)) {
      log_step(STEP, sprintf("  panel-size: %s fold, k=%d skipped (lineages present: %s)",
                             h, k, paste(intersect(LINS, p_k$module), collapse = ",")))
      next
    }
    ev <- evaluate(module_scores(D_variants$pooledRef, p_k), idx_h)
    ks[[paste(h, k)]] <- data.frame(heldout = h, k = k, minAUC = min(ev$per["AUC_vs_other_lineages", ], na.rm = TRUE),
                                    identity_acc = ev$identity_accuracy_induced)
  }
}
ks_df <- bind_rows(ks)
write.csv(ks_df, file.path(OUT, "15C_panel_size_LOTO.csv"), row.names = FALSE)

noise_rows <- list()
for (vn in c("ScoreCard | pooled refs", "ScoreCard | GAPDH", "Canonical | pooled refs", "Canonical | GAPDH+ACTB")) {
  v <- VARIANTS[[vn]]; P <- v$P %>% filter(module %in% LINS)
  D0 <- D_variants[[v$D]][unique(P$ensembl_id), , drop = FALSE]
  for (sdv in PARC$noise_sd) {
    res <- replicate(PARC$n_sim, {
      Dn <- D0 + matrix(rnorm(length(D0), 0, sdv), nrow = nrow(D0))
      ev <- evaluate(module_scores(Dn, P), all_idx)
      c(min(ev$per["AUC_vs_other_lineages", ], na.rm = TRUE), ev$identity_accuracy_induced)
    })
    noise_rows[[paste(vn, sdv)]] <- data.frame(panel = vn, noise_sd_Cq = sdv,
                                               minAUC_mean = mean(res[1, ]), minAUC_q05 = quantile(res[1, ], 0.05),
                                               identity_acc_mean = mean(res[2, ]))
  }
}
noise_df <- bind_rows(noise_rows); rownames(noise_df) <- NULL
write.csv(noise_df, file.path(OUT, "15C_noise_robustness.csv"), row.names = FALSE)

t1 <- list()
for (L in LINS) {
  P <- panel %>% filter(module == L)
  if (!nrow(P)) next
  for (rn in c("matched", "GAPDH", "pooled")) {
    refs <- switch(rn, matched = REF_MATCHED[[L]], GAPDH = REF_GAPDH, pooled = REF_POOLED)
    if (!any(!is.na(refs) & refs %in% GENES)) { log_step(STEP, sprintf("  Tier-1 %s/%s: refs not in data, skipped", L, rn)); next }
    E <- norm_E(refs)
    for (tp in TPS) {
      ii <- which(cd$Lineage == L & cd$Time == tp & cd$Treatment == "Induced")
      cc <- which(cd$Lineage == L & cd$Time == tp & cd$Treatment == "Control")
      d  <- E[P$ensembl_id, c(ii, cc), drop = FALSE] - rowMeans(E[P$ensembl_id, cc, drop = FALSE])
      sc <- colMeans(d * P$sgn)
      t1[[paste(L, rn, tp)]] <- data.frame(lineage = L, reference = rn, time = tp,
                                           refs = paste(sym_of(refs), collapse = "+"),
                                           mean_score_induced = mean(sc[seq_along(ii)]),
                                           sd_score_induced = sd(sc[seq_along(ii)]),
                                           AUC_induced_vs_control = auc(sc[seq_along(ii)], sc[length(ii) + seq_along(cc)]))
    }
  }
}
t1_df <- bind_rows(t1)
write.csv(t1_df, file.path(OUT, "15C_tier1_within_lineage_induction.csv"), row.names = FALSE)

ext_panel <- bind_rows(panel %>% transmute(panel = "ScoreCard", module, symbol, ensembl_id, sgn),
                       canon_panel %>% transmute(panel = "Canonical", module, symbol, ensembl_id, sgn))

lr30 <- rc_all$up %>% group_by(lineage) %>% slice_head(n = 30) %>% ungroup() %>%
  transmute(panel = "LR_top30", module = lineage, symbol, ensembl_id, sgn = 1)
ext_panel <- bind_rows(ext_panel, lr30)
write.csv(ext_panel, file.path(OUT, "15C_panel_for_external.csv"), row.names = FALSE)

theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))
grp_lab <- function(df) df %>% mutate(group = ifelse(Treatment == "Control", paste0(Lineage, " ctrl"), Lineage),
                                      Time = factor(Time, levels = TPS))

hm <- scores_df %>% filter(panel %in% c("ScoreCard | pooled refs", "Canonical | GAPDH+ACTB")) %>%
  pivot_longer(cols = any_of(c(LINS, "Exposure", "Drift")), names_to = "module", values_to = "score") %>%
  filter(!is.na(score)) %>% grp_lab() %>%
  group_by(panel, module, group, Time) %>% summarise(score = mean(score), .groups = "drop") %>%
  mutate(module = factor(module, levels = rev(c(LINS, "Exposure", "Drift"))),
         group = factor(group, levels = c(LINS, paste0(LINS, " ctrl"))))
lim <- max(2, quantile(abs(hm$score), 0.98))
p_hm <- ggplot(hm, aes(Time, module, fill = pmax(pmin(score, lim), -lim))) + geom_tile(colour = "white") +
  facet_grid(panel ~ group, scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim)) +
  labs(x = NULL, y = NULL, fill = "Module score\n(log2, vs ctrl)") + theme15 +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

bx <- scores_df %>% filter(panel %in% c("ScoreCard | pooled refs", "Canonical | GAPDH+ACTB"), Treatment == "Induced") %>%
  pivot_longer(cols = all_of(LINS), names_to = "module", values_to = "score") %>%
  mutate(module = factor(paste(LIN_LABEL[module], "module"), levels = paste(LIN_LABEL[LINS], "module")),
         Lineage = factor(Lineage, levels = LINS))
p_bx <- ggplot(bx, aes(Lineage, score, fill = Lineage)) + geom_boxplot(outlier.size = 0.5, width = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.3) + facet_grid(panel ~ module) +
  scale_fill_manual(values = LIN_COL) +
  labs(x = "Induced cultures of lineage", y = "Module score (log2)", fill = NULL) + theme15

au <- bind_rows(perf_df %>% mutate(set = "In-sample"),
                loto_df %>% group_by(panel) %>% summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE))) %>% mutate(set = "LOTO (mean)")) %>%
  select(panel, set, AUC_Adi, AUC_Ost, AUC_Cho) %>%
  pivot_longer(starts_with("AUC_"), names_to = "module", values_to = "AUC") %>%
  mutate(module = sub("AUC_", "", module))
p_au <- ggplot(au, aes(module, AUC, fill = panel)) + geom_col(position = position_dodge(0.85), width = 0.8) +
  geom_hline(yintercept = 0.5, linetype = 2) + facet_wrap(~ set) + coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Identity module", y = "AUC: own lineage vs other induced lineages", fill = NULL) + theme15 +
  theme(legend.position = "bottom") + guides(fill = guide_legend(ncol = 2))

p_k <- ks_df %>% group_by(k) %>% summarise(minAUC = mean(minAUC), acc = mean(identity_acc), .groups = "drop") %>%
  ggplot(aes(k, minAUC)) + geom_line() + geom_point() +
  geom_hline(yintercept = mean(loto_df$minAUC_vs_other_lineages[loto_df$panel == "Canonical | GAPDH+ACTB"]),
             linetype = 2, colour = "grey40") +
  labs(x = "Genes per identity module (LOTO)", y = "Min AUC across lineages", caption = "dashed: canonical panel") + theme15
p_n <- ggplot(noise_df, aes(noise_sd_Cq, minAUC_mean, colour = panel)) + geom_line() + geom_point() +
  labs(x = "Added qPCR noise (SD, Cq)", y = "Min AUC across lineages", colour = NULL) + theme15 + theme(legend.position = "bottom")
save_cross_fig(p_hm, "15C_scorecard_heatmap", FIG_SUB, width = 12, height = 5)
save_cross_fig(p_bx, "15C_identity_scores", FIG_SUB, width = 10, height = 6)
save_cross_fig((p_au | (p_k / p_n)) + plot_layout(widths = c(1.6, 1)) + plot_annotation(tag_levels = "a"),
               "15C_performance", FIG_SUB, width = 13, height = 6.5)

sink(file.path(OUT, "15C_SUMMARY.txt"))
cat("15C summary\n---\n")
cat(sprintf("Pooled refs: %s [%s]\n", paste(sym_of(REF_POOLED), collapse = "+"), REF_POOLED_TIER))
cat("Matched refs:", paste(sapply(LINS, function(L) paste0(L, "=", paste(sym_of(REF_MATCHED[[L]]), collapse = "+"))), collapse = "; "), "\n\n")
cat("Panel:\n"); print(as.data.frame(panel[, c("module", "symbol", "sgn", "n_LR", "n_LRs", "did_score", "TPM_ind_target", "hypoxia_3D")]))
cat("\nCandidates available (up, after filters) per lineage:\n"); print(table(rc_all$up$lineage))
cat("\nFull-data performance:\n"); print(perf_df)
cat("\nReadout window (14-21 d) and cross-window transfer:\n"); print(perf_win_df)
cat("\nLOTO by fold:\n"); print(loto_df)
cat("\nLOTO panel stability (Jaccard vs full panel):\n"); print(jac)
cat("\nPanel size (LOTO mean):\n"); print(as.data.frame(ks_df %>% group_by(k) %>% summarise(minAUC = mean(minAUC), acc = mean(identity_acc))))
cat("\nNoise robustness:\n"); print(noise_df)
cat("\nTier-1 within-lineage induction:\n"); print(t1_df)
cat("\nIf an identity module has <3 genes: rerun with PARC$min_tpm <- 5 or PARC$persist_min <- 1 and report both.\n")
sink()
log_step(STEP, "15C done")
