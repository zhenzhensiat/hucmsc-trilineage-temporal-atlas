# Compare equal-input and composition-corrected frames and evaluate LOTO reference shifts.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(DESeq2) })
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15B2"; FIG_SUB <- "15B_MatchedReference"
OUT  <- file.path(CROSS_DATA, "15B2"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; SYM <- J$SYM; CT <- J$CT; GENES <- J$GENES
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d")
PAIRS <- list(c("Adi", "Ost"), c("Adi", "Cho"), c("Ost", "Cho"))
key <- function(type, tp, A, B = "NA") paste(type, tp, A, B, sep = "|")
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
ens_of <- function(s) names(SYM)[match(s, SYM)]

MIN_TPM_ALL <- 1; MIN_MEAN_TPM <- 32; MAX_CV <- 0.20; MAX_LFC <- 0.20; MAX_CORR <- 0.80
RELAX_CV <- 0.30; RELAX_LFC <- 0.50; N_STAB <- 300

stopifnot(all(GENES %in% rownames(tpm)))
tpm <- tpm[GENES, , drop = FALSE]
grp <- as.character(cd$group)

nc <- DESeq2::counts(J$dds, normalized = TRUE)
if (!is.null(colnames(nc)) && !is.null(colnames(tpm)) && all(colnames(tpm) %in% colnames(nc))) nc <- nc[, colnames(tpm)]
stopifnot(ncol(nc) == ncol(tpm), all(GENES %in% rownames(nc)))
nc <- nc[GENES, , drop = FALSE]
F_TPM <- log2(tpm + 0.1)
F_MOR <- log2(nc + 0.5)
gmean <- function(F) { G <- sapply(levels(cd$group), function(g) rowMeans(F[, grp == g, drop = FALSE])); rownames(G) <- GENES; G }
GM <- list(TPM = gmean(F_TPM), MOR = gmean(F_MOR))
gn <- function(L, trt, tp) paste(L, trt, tp, sep = "_")
stopifnot(gn("Adi", "Induced", "4d") %in% colnames(GM$TPM))
lfc_frame <- function(fr, type, tp, A, B = "NA") {
  if (fr == "DESeq2") { v <- CT[[key(type, tp, A, B)]]$log2FC; names(v) <- GENES; return(v) }
  G <- GM[[fr]]
  switch(type,
    own = G[, gn(A, "Induced", tp)] - G[, gn(A, "Control", tp)],
    dir = G[, gn(A, "Induced", tp)] - G[, gn(B, "Induced", tp)],
    did = (G[, gn(A, "Induced", tp)] - G[, gn(A, "Control", tp)]) -
          (G[, gn(B, "Induced", tp)] - G[, gn(B, "Control", tp)]))
}
FRAMES <- c("TPM", "MOR", "DESeq2")

CONTR <- list()
for (tp in TPS) {
  for (L in LINS) CONTR[[paste("own", L, tp)]] <- list(type = "own", tp = tp, A = L, B = "NA", pair = L)
  for (p in PAIRS) for (ty in c("dir", "did"))
    CONTR[[paste(ty, paste(p, collapse = "-"), tp)]] <- list(type = ty, tp = tp, A = p[1], B = p[2], pair = paste(p, collapse = "-"))
}

rec <- read.csv(file.path(CROSS_DATA, "15B", "15B_recommended_refs_by_scope.csv"), stringsAsFactors = FALSE)
top2 <- function(sc) { x <- unlist(rec[rec$scope == sc, c("ens1", "ens2")]); x[!is.na(x)] }
STRAT <- list(
  "GAPDH" = ens_of("GAPDH"), "ACTB" = ens_of("ACTB"), "GAPDH+ACTB" = ens_of(c("GAPDH", "ACTB")),
  "Lineage Adi (15B)" = top2("Lineage_Adi"), "Lineage Ost (15B)" = top2("Lineage_Ost"),
  "Lineage Cho (15B)" = top2("Lineage_Cho"),
  "Pair Adi-Ost (15B)" = top2("Pair_AdiOst"), "Pair Adi-Cho (15B)" = top2("Pair_AdiCho"),
  "Pair Ost-Cho (15B)" = top2("Pair_OstCho"), "Monolayer (15B)" = top2("Monolayer"),
  "Pooled (15B)" = top2("Pooled_all"))
if (exists("ref_ranking") && length(ref_ranking)) for (L in LINS) {
  rr <- ref_ranking[[L]]
  if (!is.null(rr) && "final_rank" %in% colnames(rr)) {
    rr <- rr[order(rr$final_rank), ]
    STRAT[[sprintf("Lineage %s (within-lineage)", L)]] <- head(rr$ensembl_id, 2)
  }
}
STRAT <- lapply(STRAT, function(e) e[!is.na(e) & e %in% GENES])
STRAT <- STRAT[vapply(STRAT, length, integer(1)) > 0]
log_step(STEP, paste("Strategies:", paste(sprintf("%s=%s", names(STRAT), vapply(STRAT, function(e) paste(sym_of(e), collapse = "+"), "")), collapse = "; ")))

lrg <- J$lr_gene %>% filter(robust) %>% group_by(lineage) %>%
  arrange(desc(n_tp_LR_strict), desc(mean_did_min), .by_group = TRUE) %>% slice_head(n = 20) %>% ungroup()
targets <- unique(c(ens_of(unlist(J$CANON)), lrg$ensembl_id))
targets <- targets[!is.na(targets) & targets %in% GENES]
call3 <- function(x) ifelse(x > 1, 1L, ifelse(x < -1, -1L, 0L))

LFC <- lapply(FRAMES, function(fr) lapply(CONTR, function(cc) lfc_frame(fr, cc$type, cc$tp, cc$A, cc$B)))
names(LFC) <- FRAMES
rows <- list()
for (fr in FRAMES) for (sn in names(STRAT)) for (cn in names(CONTR)) {
  cc <- CONTR[[cn]]; l <- LFC[[fr]][[cn]]
  b <- mean(l[STRAT[[sn]]], na.rm = TRUE)
  truth <- l[targets]; est <- truth - b
  rows[[paste(fr, sn, cn)]] <- data.frame(frame = fr, strategy = sn, contrast = cn, ctype = cc$type, pair = cc$pair,
                                          time = cc$tp, bias = b,
                                          calls_changed = sum(call3(truth) != call3(est), na.rm = TRUE),
                                          stringsAsFactors = FALSE)
}
bias_df <- bind_rows(rows)
write.csv(bias_df, file.path(OUT, "15B2_bias_by_frame.csv"), row.names = FALSE)
bias_sum <- bias_df %>% group_by(frame, strategy, ctype, pair) %>%
  summarise(max_abs_bias = max(abs(bias)), worst_time = time[which.max(abs(bias))],
            calls_changed = sum(calls_changed), .groups = "drop")
write.csv(bias_sum, file.path(OUT, "15B2_bias_summary_by_frame.csv"), row.names = FALSE)

own_map <- data.frame(
  strategy = c("Lineage Adi (15B)", "Lineage Ost (15B)", "Lineage Cho (15B)",
               "Pair Adi-Ost (15B)", "Pair Adi-Cho (15B)", "Pair Ost-Cho (15B)"),
  ctype = c("own", "own", "own", "dir", "dir", "dir"),
  pair = c("Adi", "Ost", "Cho", "Adi-Ost", "Adi-Cho", "Ost-Cho"), stringsAsFactors = FALSE)
rank_tbl <- bind_rows(lapply(seq_len(nrow(own_map)), function(i) {
  m <- own_map[i, ]
  bias_sum %>% filter(ctype == m$ctype, pair == m$pair) %>% group_by(frame) %>%
    mutate(rank_of_matched = rank(max_abs_bias)[strategy == m$strategy][1],
           best_strategy = strategy[which.min(max_abs_bias)],
           best_bias = min(max_abs_bias)) %>%
    filter(strategy == m$strategy) %>% ungroup() %>%
    transmute(comparison = paste(m$ctype, m$pair), matched = m$strategy, frame, matched_max_bias = max_abs_bias,
              rank_of_matched, n_strategies = length(STRAT), best_strategy, best_bias)
}))
write.csv(rank_tbl, file.path(OUT, "15B2_matched_rank_by_frame.csv"), row.names = FALSE)

expr_ok <- rowMeans(tpm) >= 1
off_df <- bind_rows(lapply(names(CONTR), function(cn) {
  cc <- CONTR[[cn]]; d <- LFC$TPM[[cn]] - LFC$MOR[[cn]]
  data.frame(contrast = cn, ctype = cc$type, pair = cc$pair, time = cc$tp,
             median_offset_TPM_minus_MOR = median(d[expr_ok], na.rm = TRUE),
             IQR_offset = IQR(d[expr_ok], na.rm = TRUE), stringsAsFactors = FALSE)
}))
write.csv(off_df, file.path(OUT, "15B2_frame_offset_by_contrast.csv"), row.names = FALSE)

calc_geNorm_M <- function(L) {
  n <- nrow(L); M <- numeric(n); names(M) <- rownames(L)
  for (i in seq_len(n)) { R <- sweep(L[-i, , drop = FALSE], 2, L[i, ]); M[i] <- mean(apply(R, 1, stats::sd)) }
  M
}
calc_NormFinder <- function(L, groups) {
  ug <- unique(groups)
  intra <- sapply(ug, function(g) apply(L[, groups == g, drop = FALSE], 1, stats::var))
  gm <- sapply(ug, function(g) rowMeans(L[, groups == g, drop = FALSE]))
  sqrt(rowMeans(intra, na.rm = TRUE) + apply(gm, 1, stats::var))
}
coreg_prune <- function(L, cv) {
  keep <- rownames(L); if (length(keep) < 2) return(keep)
  cm <- abs(cor(t(L))); cm[is.na(cm)] <- 0; diag(cm) <- 0
  repeat {
    if (length(keep) < 2) break
    sub <- cm[keep, keep]; mx <- max(sub); if (mx < MAX_CORR) break
    ij <- which(sub == mx, arr.ind = TRUE)[1, ]; g1 <- keep[ij[1]]; g2 <- keep[ij[2]]
    keep <- setdiff(keep, ifelse(cv[g1] > cv[g2], g1, g2))
  }
  keep
}
select_refs <- function(idx) {
  X <- tpm[, idx, drop = FALSE]; g <- droplevels(cd$group[idx]); tim <- as.character(cd$Time[idx])
  pass_expr <- apply(X, 1, min) >= MIN_TPM_ALL & rowMeans(X) >= MIN_MEAN_TPM
  Xe <- X[pass_expr, , drop = FALSE]
  cv <- apply(Xe, 1, stats::sd) / rowMeans(Xe)
  max_lfc <- rep(0, nrow(Xe)); names(max_lfc) <- rownames(Xe)
  for (tp in unique(tim)) {
    gs <- unique(as.character(g[tim == tp])); if (length(gs) < 2) next
    gm <- sapply(gs, function(x) log2(rowMeans(Xe[, g == x, drop = FALSE]) + 0.1))
    max_lfc <- pmax(max_lfc, apply(gm, 1, max) - apply(gm, 1, min))
  }
  p_all <- cv < MAX_CV & max_lfc < MAX_LFC
  Le <- log2(Xe + 1)
  kept <- if (sum(p_all) >= 2) coreg_prune(Le[p_all, , drop = FALSE], cv) else names(which(p_all))
  cand <- unique(c(names(which(p_all)), names(sort(cv))[seq_len(min(N_STAB, length(cv)))]))
  Lc <- Le[cand, , drop = FALSE]
  comp <- (rank(calc_geNorm_M(Lc)) * rank(calc_NormFinder(Lc, as.character(g))) * rank(apply(Lc, 1, stats::sd)))^(1/3)
  ord <- cand[order(comp)]
  tier <- "strict"; pick <- ord[ord %in% kept & p_all[ord]]
  if (length(pick) < 2) { tier <- "relaxed"; pick <- ord[cv[ord] < RELAX_CV & max_lfc[ord] < RELAX_LFC] }
  if (length(pick) < 2) { tier <- "best available"; pick <- ord }
  list(refs = head(pick, 2), tier = tier)
}
LOTO_SCOPES <- list(
  Lineage_Adi = list(lins = "Adi", ctype = "own", pair = "Adi"),
  Lineage_Ost = list(lins = "Ost", ctype = "own", pair = "Ost"),
  Lineage_Cho = list(lins = "Cho", ctype = "own", pair = "Cho"),
  Pair_AdiOst = list(lins = c("Adi", "Ost"), ctype = "dir", pair = "Adi-Ost"),
  Pair_AdiCho = list(lins = c("Adi", "Cho"), ctype = "dir", pair = "Adi-Cho"),
  Pair_OstCho = list(lins = c("Ost", "Cho"), ctype = "dir", pair = "Ost-Cho"))
loto_rows <- list()
for (sc in names(LOTO_SCOPES)) {
  S <- LOTO_SCOPES[[sc]]; full <- top2(sc)
  for (h in TPS) {
    idx <- which(cd$Lineage %in% S$lins & cd$Time != h)
    sel <- select_refs(idx)
    cns <- names(CONTR)[vapply(CONTR, function(cc) cc$tp == h && cc$pair == S$pair &&
                                 (cc$type == S$ctype || (S$ctype == "dir" && cc$type == "did")), logical(1))]
    for (cn in cns) for (fr in c("TPM", "DESeq2")) {
      l <- LFC[[fr]][[cn]]
      loto_rows[[paste(sc, h, cn, fr)]] <- data.frame(
        scope = sc, heldout = h, contrast = cn, ctype = CONTR[[cn]]$type, frame = fr,
        loto_refs = paste(sym_of(sel$refs), collapse = "+"), loto_tier = sel$tier,
        same_as_full = setequal(sel$refs, full),
        bias_loto_refs = mean(l[sel$refs], na.rm = TRUE),
        bias_full_refs = mean(l[full], na.rm = TRUE),
        bias_GAPDH = mean(l[ens_of("GAPDH")], na.rm = TRUE), stringsAsFactors = FALSE)
    }
  }
  log_step(STEP, sprintf("  LOTO %s done", sc))
}
loto_df <- bind_rows(loto_rows)
write.csv(loto_df, file.path(OUT, "15B2_LOTO_reference_bias.csv"), row.names = FALSE)

T1 <- data.frame(
  comparison = c("Adipogenic induced vs control", "Osteogenic induced vs control", "Chondrogenic induced vs control",
                 "Adipogenic vs osteogenic", "Adipogenic vs chondrogenic", "Osteogenic vs chondrogenic", "All three lineages"),
  scope = c("Lineage_Adi", "Lineage_Ost", "Lineage_Cho", "Pair_AdiOst", "Pair_AdiCho", "Pair_OstCho", "Pooled_all"),
  strategy = c("Lineage Adi (15B)", "Lineage Ost (15B)", "Lineage Cho (15B)", "Pair Adi-Ost (15B)",
               "Pair Adi-Cho (15B)", "Pair Ost-Cho (15B)", "Pooled (15B)"),
  ctype = c("own", "own", "own", "dir", "dir", "dir", "dir"),
  pair = c("Adi", "Ost", "Cho", "Adi-Ost", "Adi-Cho", "Ost-Cho", NA), stringsAsFactors = FALSE)
mx <- function(fr, st, ct, pr) {
  x <- bias_sum %>% filter(frame == fr, strategy == st, ctype == ct, is.na(pr) | pair == pr)
  if (!nrow(x)) NA_real_ else max(x$max_abs_bias)
}
T1$pair_genes <- vapply(T1$scope, function(sc) paste(sym_of(top2(sc)), collapse = " + "), "")
T1$tier <- rec$tier[match(T1$scope, rec$scope)]
T1$max_shift_TPM <- mapply(mx, "TPM", T1$strategy, T1$ctype, T1$pair)
T1$max_shift_DESeq2 <- mapply(mx, "DESeq2", T1$strategy, T1$ctype, T1$pair)
T1$max_shift_GAPDH_TPM <- mapply(mx, "TPM", "GAPDH", T1$ctype, T1$pair)
T1$max_shift_GAPDH_DESeq2 <- mapply(mx, "DESeq2", "GAPDH", T1$ctype, T1$pair)
T1$max_shift_LOTO_TPM <- vapply(T1$scope, function(sc) {
  x <- loto_df %>% filter(scope == sc, frame == "TPM", ctype == ifelse(grepl("^Lineage", sc), "own", "dir"))
  if (!nrow(x)) NA_real_ else max(abs(x$bias_loto_refs))
}, numeric(1))
write.csv(T1, file.path(OUT, "15B2_table1_candidate.csv"), row.names = FALSE)

hm <- bias_sum %>% filter(ctype %in% c("own", "dir"), frame %in% c("TPM", "DESeq2")) %>%
  mutate(col = paste(ctype, pair))
p <- ggplot(hm, aes(col, strategy, fill = max_abs_bias)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", max_abs_bias)), size = 2.3) +
  scale_fill_gradient(low = "white", high = "firebrick", limits = c(0, NA)) + facet_wrap(~ frame) +
  labs(x = "Comparison (max over 4 time points)", y = NULL, fill = "max |shift|\n(log2)") + theme15 +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_cross_fig(p, "15B2_bias_by_frame", FIG_SUB, width = 12, height = 5)
p2 <- ggplot(off_df %>% filter(ctype == "own"), aes(time, median_offset_TPM_minus_MOR, fill = pair)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_x_discrete(limits = TPS) + geom_hline(yintercept = 0, colour = "grey40") +
  labs(x = NULL, y = "Median log2FC offset (TPM - MOR)", fill = NULL) + theme15
save_cross_fig(p2, "15B2_frame_offset_own", FIG_SUB, width = 6.2, height = 3.4)

sink(file.path(OUT, "15B2_SUMMARY.txt"))
cat("15B2 reference frames and LOTO\n---\n\n")
cat("Strategies:\n"); for (sn in names(STRAT)) cat(sprintf("  %-28s %s\n", sn, paste(sym_of(STRAT[[sn]]), collapse = " + ")))
cat("\nRank of the matched pair in its own comparison (1 = smallest max|shift|):\n"); print(as.data.frame(rank_tbl), row.names = FALSE)
cat("\nGlobal frame offset (median TPM - MOR) for own contrasts:\n")
print(as.data.frame(off_df %>% filter(ctype == "own") %>% select(pair, time, median_offset_TPM_minus_MOR, IQR_offset)), row.names = FALSE)
cat("\nTable 1 candidate:\n"); print(as.data.frame(T1), row.names = FALSE)
cat("\nLOTO: fraction of folds in which the full-data pair was reselected:\n")
print(as.data.frame(loto_df %>% filter(frame == "TPM") %>% distinct(scope, heldout, same_as_full) %>%
                      group_by(scope) %>% summarise(frac_same = mean(same_as_full), .groups = "drop")), row.names = FALSE)
cat("\nLOTO max |shift| at the held-out time point (TPM frame): LOTO refs vs GAPDH\n")
print(as.data.frame(loto_df %>% filter(frame == "TPM") %>% group_by(scope, ctype) %>%
                      summarise(max_loto = max(abs(bias_loto_refs)), max_GAPDH = max(abs(bias_GAPDH)), .groups = "drop")), row.names = FALSE)
sink()
log_step(STEP, "15B2 done")
