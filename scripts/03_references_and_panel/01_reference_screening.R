# Screen and rank comparison-matched RT-qPCR reference genes across eight scopes.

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

STEP    <- "15B"
FIG_SUB <- "15B_MatchedReference"
OUT     <- file.path(CROSS_DATA, "15B")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; SYM <- J$SYM; CT <- J$CT; GENES <- J$GENES
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d")
PAIRS <- list(c("Adi", "Ost"), c("Adi", "Cho"), c("Ost", "Cho"))
key <- function(type, tp, A, B = "NA") paste(type, tp, A, B, sep = "|")
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
ens_of <- function(s) names(SYM)[match(s, SYM)]

MIN_TPM_ALL  <- 1
MIN_MEAN_TPM <- 32
MAX_CV       <- 0.20
MAX_LFC      <- 0.20
MAX_CORR     <- 0.80
RELAX_CV     <- 0.30
RELAX_LFC    <- 0.50
N_STAB       <- 300
log_step(STEP, "Matched reference genes by comparison scope")

SCOPES <- list(
  Pooled_all  = rep(TRUE, nrow(cd)),
  Monolayer   = !(cd$Lineage == "Cho" & cd$Treatment == "Induced"),
  Pair_AdiOst = cd$Lineage %in% c("Adi", "Ost"),
  Pair_AdiCho = cd$Lineage %in% c("Adi", "Cho"),
  Pair_OstCho = cd$Lineage %in% c("Ost", "Cho"),
  Lineage_Adi = cd$Lineage == "Adi",
  Lineage_Ost = cd$Lineage == "Ost",
  Lineage_Cho = cd$Lineage == "Cho")

calc_geNorm_M <- function(L) {
  n <- nrow(L); M <- numeric(n); names(M) <- rownames(L)
  for (i in seq_len(n)) {
    R <- sweep(L[-i, , drop = FALSE], 2, L[i, ])
    M[i] <- mean(apply(R, 1, stats::sd))
  }
  M
}
calc_NormFinder <- function(L, groups) {
  ug <- unique(groups)
  intra <- sapply(ug, function(g) apply(L[, groups == g, drop = FALSE], 1, stats::var))
  gm    <- sapply(ug, function(g) rowMeans(L[, groups == g, drop = FALSE]))
  sqrt(rowMeans(intra, na.rm = TRUE) + apply(gm, 1, stats::var))
}
coreg_prune <- function(L, cv) {
  keep <- rownames(L)
  if (length(keep) < 2) return(keep)
  cm <- abs(cor(t(L))); cm[is.na(cm)] <- 0; diag(cm) <- 0
  repeat {
    if (length(keep) < 2) break
    sub <- cm[keep, keep]
    mx <- max(sub)
    if (mx < MAX_CORR) break
    ij <- which(sub == mx, arr.ind = TRUE)[1, ]
    g1 <- keep[ij[1]]; g2 <- keep[ij[2]]
    keep <- setdiff(keep, ifelse(cv[g1] > cv[g2], g1, g2))
  }
  keep
}

funnel <- list(); rankings <- list(); recommend <- list(); pass_sets <- list()
for (sc in names(SCOPES)) {
  idx <- which(SCOPES[[sc]])
  X   <- tpm[, idx, drop = FALSE]
  grp <- droplevels(cd$group[idx])
  tim <- cd$Time[idx]
  pass_expr <- apply(X, 1, min) >= MIN_TPM_ALL & rowMeans(X) >= MIN_MEAN_TPM
  Xe  <- X[pass_expr, , drop = FALSE]
  cv  <- apply(Xe, 1, stats::sd) / rowMeans(Xe)

  max_lfc <- rep(0, nrow(Xe)); names(max_lfc) <- rownames(Xe)
  worst_tp <- rep(NA_character_, nrow(Xe))
  for (tp in TPS) {
    gs <- unique(as.character(grp[tim == tp]))
    if (length(gs) < 2) next
    gm <- sapply(gs, function(g) log2(rowMeans(Xe[, grp == g, drop = FALSE]) + 0.1))
    rng <- apply(gm, 1, max) - apply(gm, 1, min)
    upd <- rng > max_lfc
    worst_tp[upd] <- tp
    max_lfc <- pmax(max_lfc, rng)
  }
  p_cv  <- cv < MAX_CV
  p_lfc <- max_lfc < MAX_LFC
  p_all <- p_cv & p_lfc
  Le <- log2(Xe + 1)
  kept_coreg <- if (sum(p_all) >= 2) coreg_prune(Le[p_all, , drop = FALSE], cv) else names(which(p_all))
  pass_sets[[sc]] <- names(which(p_all))
  funnel[[sc]] <- data.frame(scope = sc, n_samples = length(idx), n_groups = nlevels(grp),
                             n_expressed = nrow(Xe), n_CV = sum(p_cv), n_CV_LFC = sum(p_all),
                             n_after_coreg = length(kept_coreg),
                             n_relaxed = sum(cv < RELAX_CV & max_lfc < RELAX_LFC))

  cand <- unique(c(names(which(p_all)), names(sort(cv))[seq_len(min(N_STAB, length(cv)))]))
  Lc <- Le[cand, , drop = FALSE]
  gM <- calc_geNorm_M(Lc)
  NF <- calc_NormFinder(Lc, as.character(grp))
  BK <- apply(Lc, 1, stats::sd)
  rk <- data.frame(scope = sc, ensembl_id = cand, symbol = sym_of(cand),
                   mean_TPM = rowMeans(Xe[cand, , drop = FALSE]), CV = cv[cand],
                   max_abs_LFC = max_lfc[cand], worst_time = worst_tp[match(cand, rownames(Xe))],
                   pass_CV = p_cv[cand], pass_LFC = p_lfc[cand], pass_all = p_all[cand],
                   kept_after_coreg = cand %in% kept_coreg,
                   relaxed_pass = cv[cand] < RELAX_CV & max_lfc[cand] < RELAX_LFC,
                   geNorm_M = gM[cand], NormFinder = NF[cand], BestKeeper_SD = BK[cand],
                   stringsAsFactors = FALSE)
  rk$comprehensive <- (rank(rk$geNorm_M) * rank(rk$NormFinder) * rank(rk$BestKeeper_SD))^(1/3)
  rk <- rk[order(rk$comprehensive), ]
  rk$rank <- seq_len(nrow(rk))
  rownames(rk) <- NULL
  rankings[[sc]] <- rk

  tier <- "strict"
  pick <- rk$ensembl_id[rk$pass_all & rk$kept_after_coreg]
  if (length(pick) < 2) { tier <- "relaxed (CV<0.30, |LFC|<0.50)"; pick <- rk$ensembl_id[rk$relaxed_pass] }
  if (length(pick) < 2) { tier <- "best available (fails thresholds)"; pick <- rk$ensembl_id }
  top <- head(pick, 3)

  ord <- rk$ensembl_id[rk$ensembl_id %in% pick]
  V <- numeric(0)
  if (length(ord) >= 3) V <- sapply(2:min(6, length(ord) - 1), function(n) {
    nf1 <- colMeans(Le[ord[1:n], , drop = FALSE]); nf2 <- colMeans(Le[ord[1:(n + 1)], , drop = FALSE])
    stats::sd(nf1 - nf2)
  })
  recommend[[sc]] <- data.frame(scope = sc, tier = tier,
                                ref1 = sym_of(top[1]), ref2 = sym_of(top[2]), ref3 = sym_of(top[3]),
                                ens1 = top[1], ens2 = top[2], ens3 = top[3],
                                V2_3 = ifelse(length(V) >= 1, V[1], NA), V3_4 = ifelse(length(V) >= 2, V[2], NA),
                                stringsAsFactors = FALSE)
  write.csv(rk, file.path(OUT, sprintf("15B_ranking_%s.csv", sc)), row.names = FALSE)
  log_step(STEP, sprintf("  %-12s n=%2d | expr %5d | CV %4d | CV+LFC %3d | coreg %3d | tier: %s | top: %s, %s",
                         sc, length(idx), nrow(Xe), sum(p_cv), sum(p_all), length(kept_coreg), tier,
                         sym_of(top[1]), sym_of(top[2])))
}
funnel_df <- bind_rows(funnel); rec_df <- bind_rows(recommend)
write.csv(funnel_df, file.path(OUT, "15B_funnel_by_scope.csv"), row.names = FALSE)
write.csv(rec_df, file.path(OUT, "15B_recommended_refs_by_scope.csv"), row.names = FALSE)

pa <- pass_sets$Lineage_Adi; po <- pass_sets$Lineage_Ost; pc <- pass_sets$Lineage_Cho
inter <- data.frame(
  set = c("Adi", "Ost", "Cho", "Adi&Ost", "Adi&Cho", "Ost&Cho", "Adi&Ost&Cho", "Pooled_all (direct)", "Monolayer (direct)"),
  n = c(length(pa), length(po), length(pc), length(intersect(pa, po)), length(intersect(pa, pc)),
        length(intersect(po, pc)), length(Reduce(intersect, list(pa, po, pc))),
        length(pass_sets$Pooled_all), length(pass_sets$Monolayer)),
  genes = c(NA, NA, NA, paste(sym_of(intersect(pa, po)), collapse = ";"), paste(sym_of(intersect(pa, pc)), collapse = ";"),
            paste(sym_of(intersect(po, pc)), collapse = ";"), paste(sym_of(Reduce(intersect, list(pa, po, pc))), collapse = ";"),
            paste(sym_of(head(pass_sets$Pooled_all, 30)), collapse = ";"), paste(sym_of(head(pass_sets$Monolayer, 30)), collapse = ";")))
write.csv(inter, file.path(OUT, "15B_universal_reference_prepruning_check.csv"), row.names = FALSE)
log_step(STEP, "Pre-pruning intersections (compare with 11B post-pruning: Adi&Ost 5, Adi&Cho 2, Ost&Cho 0):")
print(inter[, 1:2])

lin_refs <- list()
for (lin in LINS) {
  rr <- ref_ranking[[lin]]
  rr <- rr[order(rr$final_rank), ]
  lin_refs[[lin]] <- head(rr$ensembl_id, 2)
}
cross <- bind_rows(lapply(LINS, function(lin) bind_rows(lapply(names(SCOPES), function(sc) {
  rk <- rankings[[sc]]
  bind_rows(lapply(lin_refs[[lin]], function(e) {
    i <- match(e, rk$ensembl_id)
    data.frame(source_lineage = lin, gene = sym_of(e), scope = sc,
               in_candidates = !is.na(i),
               CV = if (!is.na(i)) rk$CV[i] else NA, max_abs_LFC = if (!is.na(i)) rk$max_abs_LFC[i] else NA,
               worst_time = if (!is.na(i)) rk$worst_time[i] else NA,
               pass_all = if (!is.na(i)) rk$pass_all[i] else FALSE, rank_in_scope = if (!is.na(i)) rk$rank[i] else NA)
  }))
}))))
write.csv(cross, file.path(OUT, "15B_lineage_refs_crosscheck.csv"), row.names = FALSE)

HKG <- c("GAPDH", "ACTB", "B2M", "HPRT1", "TBP", "RPLP0", "PPIA", "YWHAZ", "UBC", "GUSB", "HMBS",
         "SDHA", "RPL13A", "EEF1A1", "TFRC", "PGK1")
hk_rows <- list()
for (g in HKG) {
  e <- ens_of(g); if (is.na(e) || !e %in% GENES) next
  own <- sapply(LINS, function(L) sapply(TPS, function(tp) CT[[key("own", tp, L)]]$log2FC[match(e, GENES)]))
  dir <- sapply(PAIRS, function(p) sapply(TPS, function(tp) CT[[key("dir", tp, p[1], p[2])]]$log2FC[match(e, GENES)]))
  hk_rows[[g]] <- data.frame(gene = g, mean_TPM = mean(tpm[e, ]), CV_pooled = sd(tpm[e, ]) / mean(tpm[e, ]),
                             max_abs_own_Adi = max(abs(own[, "Adi"])), max_abs_own_Ost = max(abs(own[, "Ost"])),
                             max_abs_own_Cho = max(abs(own[, "Cho"])), max_abs_dir = max(abs(dir)),
                             worst_own = c("Adi", "Ost", "Cho")[which.max(apply(abs(own), 2, max))])
}
hk_df <- bind_rows(hk_rows) %>% arrange(pmax(max_abs_own_Adi, max_abs_own_Ost, max_abs_own_Cho))
write.csv(hk_df, file.path(OUT, "15B_traditional_HKG_pooled_diagnostic.csv"), row.names = FALSE)

lfc_of <- function(type, tp, A, B = "NA") CT[[key(type, tp, A, B)]]$log2FC
pooled_top <- unlist(rec_df[rec_df$scope == "Pooled_all", c("ens1", "ens2", "ens3")])
mono_top   <- unlist(rec_df[rec_df$scope == "Monolayer", c("ens1", "ens2")])
pair_top   <- lapply(c("Pair_AdiOst", "Pair_AdiCho", "Pair_OstCho"),
                     function(s) unlist(rec_df[rec_df$scope == s, c("ens1", "ens2")]))
names(pair_top) <- c("Adi-Ost", "Adi-Cho", "Ost-Cho")
best_hkg3 <- ens_of(head(hk_df$gene, 3))

STRAT <- list(
  "GAPDH"            = ens_of("GAPDH"),
  "ACTB"             = ens_of("ACTB"),
  "GAPDH+ACTB"       = ens_of(c("GAPDH", "ACTB")),
  "B2M"              = ens_of("B2M"),
  "Best 3 classic HKG" = best_hkg3,
  "Matched Adi (11B)" = lin_refs$Adi,
  "Matched Ost (11B)" = lin_refs$Ost,
  "Matched Cho (11B)" = lin_refs$Cho,
  "Pooled top2"      = pooled_top[1:2],
  "Pooled top3"      = pooled_top[1:3],
  "Monolayer top2"   = mono_top,
  "Pair Adi-Ost top2" = pair_top[["Adi-Ost"]],
  "Pair Adi-Cho top2" = pair_top[["Adi-Cho"]],
  "Pair Ost-Cho top2" = pair_top[["Ost-Cho"]])
STRAT <- lapply(STRAT, function(e) e[!is.na(e) & e %in% GENES])
STRAT <- STRAT[vapply(STRAT, length, integer(1)) > 0]

CONTR <- list()
for (tp in TPS) {
  for (L in LINS) CONTR[[paste0("own ", L, " ", tp)]] <- list(type = "own", tp = tp, A = L, B = "NA", ctype = "own", pair = L)
  for (p in PAIRS) {
    CONTR[[paste0("dir ", p[1], "-", p[2], " ", tp)]] <- list(type = "dir", tp = tp, A = p[1], B = p[2], ctype = "dir", pair = paste(p, collapse = "-"))
    CONTR[[paste0("did ", p[1], "-", p[2], " ", tp)]] <- list(type = "did", tp = tp, A = p[1], B = p[2], ctype = "did", pair = paste(p, collapse = "-"))
  }
}

lrg <- J$lr_gene %>% filter(robust) %>% group_by(lineage) %>% arrange(desc(n_tp_LR_strict), desc(mean_did_min), .by_group = TRUE) %>%
  slice_head(n = 20) %>% ungroup()
targets <- unique(c(ens_of(unlist(J$CANON)), lrg$ensembl_id))
targets <- targets[!is.na(targets) & targets %in% GENES]
tix <- match(targets, GENES)
call3 <- function(x) ifelse(x > 1, 1L, ifelse(x < -1, -1L, 0L))

lg <- log2(tpm + 0.1)
bias_rows <- list()
for (sn in names(STRAT)) {
  R  <- STRAT[[sn]]
  nf <- colMeans(lg[R, , drop = FALSE])
  resid <- nf - ave(nf, cd$group)
  noise_sd <- sqrt(sum(resid^2) / (length(nf) - nlevels(cd$group)))
  for (cn in names(CONTR)) {
    cc <- CONTR[[cn]]
    l  <- lfc_of(cc$type, cc$tp, cc$A, cc$B)
    b  <- mean(l[match(R, GENES)])
    truth <- l[tix]; est <- truth - b
    bias_rows[[paste(sn, cn)]] <- data.frame(strategy = sn, contrast = cn, ctype = cc$ctype, pair = cc$pair, time = cc$tp,
                                             bias = b, n_targets = length(tix),
                                             n_calls_changed = sum(call3(truth) != call3(est)),
                                             n_sign_flips = sum(sign(truth) != sign(est) & abs(truth) > 1),
                                             within_group_noise_sd = noise_sd)
  }
}
bias_df <- bind_rows(bias_rows)
write.csv(bias_df, file.path(OUT, "15B_normalization_bias_by_contrast.csv"), row.names = FALSE)
bias_sum <- bias_df %>% group_by(strategy, ctype, pair) %>%
  summarise(max_abs_bias = max(abs(bias)), mean_abs_bias = mean(abs(bias)),
            calls_changed = sum(n_calls_changed), noise_sd = dplyr::first(within_group_noise_sd), .groups = "drop")
write.csv(bias_sum, file.path(OUT, "15B_normalization_bias_summary.csv"), row.names = FALSE)

rec_map <- data.frame(
  comparison = c("Adi induced vs Adi control", "Ost induced vs Ost control", "Cho induced vs Cho control",
                 "Adi vs Ost (induced)", "Adi vs Cho (induced)", "Ost vs Cho (induced)", "All three lineages"),
  ctype = c("own", "own", "own", "dir", "dir", "dir", "dir"),
  pair  = c("Adi", "Ost", "Cho", "Adi-Ost", "Adi-Cho", "Ost-Cho", NA),
  strategy = c("Matched Adi (11B)", "Matched Ost (11B)", "Matched Cho (11B)",
               "Pair Adi-Ost top2", "Pair Adi-Cho top2", "Pair Ost-Cho top2", "Pooled top2"),
  stringsAsFactors = FALSE)
rec_map$refs <- sapply(rec_map$strategy, function(s) if (!is.null(STRAT[[s]])) paste(sym_of(STRAT[[s]]), collapse = "+") else NA)
mx_bias <- function(st, ct, pr) {
  sub <- bias_df[bias_df$strategy == st & bias_df$ctype == ct & (is.na(pr) | bias_df$pair == pr), ]
  if (!nrow(sub)) return(NA_real_)
  max(abs(sub$bias))
}
rec_map$max_abs_bias_recommended <- mapply(mx_bias, rec_map$strategy, rec_map$ctype, rec_map$pair)
rec_map$max_abs_bias_GAPDH       <- mapply(mx_bias, "GAPDH", rec_map$ctype, rec_map$pair)
rec_map$max_abs_bias_ACTB        <- mapply(mx_bias, "ACTB", rec_map$ctype, rec_map$pair)
write.csv(rec_map, file.path(OUT, "15B_reference_matrix_by_comparison.csv"), row.names = FALSE)
log_step(STEP, "Reference matrix by comparison:")
print(rec_map)

theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
fl <- funnel_df %>% select(scope, n_expressed, n_CV, n_CV_LFC, n_after_coreg) %>%
  pivot_longer(-scope, names_to = "step", values_to = "n") %>%
  mutate(step = factor(step, levels = c("n_expressed", "n_CV", "n_CV_LFC", "n_after_coreg"),
                       labels = c("Expressed (TPM>=1 all, mean>=32)", "CV<0.20", "+ |LFC|<0.20 all groups", "+ co-regulation pruning")),
         scope = factor(scope, levels = names(SCOPES)))
p1 <- ggplot(fl, aes(scope, n + 1, fill = step)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_y_log10() + labs(x = NULL, y = "Genes passing (log scale, +1)", fill = NULL) + theme15 +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")

bh <- bias_df %>% filter(ctype %in% c("own", "dir")) %>%
  group_by(strategy, ctype, pair) %>% summarise(max_abs_bias = max(abs(bias)), .groups = "drop") %>%
  mutate(col = paste(ctype, pair), strategy = factor(strategy, levels = rev(names(STRAT))))
p2 <- ggplot(bh, aes(col, strategy, fill = max_abs_bias)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", max_abs_bias)), size = 2.6) +
  scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, NA)) +
  labs(x = "Contrast family (max over 4 time points)", y = NULL, fill = "max |bias|\n(log2)") + theme15 +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

cc <- bias_sum %>% filter(ctype %in% c("own", "dir")) %>% group_by(strategy) %>%
  summarise(calls_changed = sum(calls_changed), .groups = "drop") %>%
  mutate(strategy = factor(strategy, levels = rev(names(STRAT))))
p3 <- ggplot(cc, aes(calls_changed, strategy)) + geom_col(fill = "grey40") +
  labs(x = sprintf("Target-gene calls changed (|LFC|>1 rule; %d targets x 24 contrasts)", length(tix)), y = NULL) + theme15

p_all <- p1 / (p2 | p3) + plot_layout(heights = c(1, 1.6)) + plot_annotation(tag_levels = "a")
save_cross_fig(p_all, "15B_matched_reference_overview", FIG_SUB, width = 13, height = 10)

sink(file.path(OUT, "15B_SUMMARY.txt"))
cat("15B summary\n---\n\nFunnel by scope:\n"); print(funnel_df)
cat("\nRecommended references by scope:\n"); print(rec_df)
cat("\nPre-pruning intersections:\n"); print(inter)
cat("\n11B lineage refs in other scopes:\n"); print(cross)
cat("\nTraditional HKG diagnostic (pooled):\n"); print(hk_df)
cat("\nReference matrix by comparison:\n"); print(rec_map)
cat("\nBias summary (own/dir):\n"); print(as.data.frame(bias_sum %>% filter(ctype != "did")))
sink()
log_step(STEP, "15B done")
