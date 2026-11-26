# Leave-one-replicate-out subsampling stability for multi-time-point robust LR genes.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(limma); library(edgeR)
})
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15F"; FIG_SUB <- "15F_Stability"
OUT <- file.path(CROSS_DATA, "15F"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PARF <- list(B = 50, padj = 0.05, lfc_own = 1, lfc_did = 1, persist = 2, top_n = 100, seed = 20261115)
set.seed(PARF$seed)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
cd <- J$coldata; GENES <- J$GENES; SYM <- J$SYM
cnt <- DESeq2::counts(J$dds)
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d")
PAIRS <- list(c("Adi", "Ost"), c("Adi", "Cho"), c("Ost", "Cho"))

gl <- function(L, trt, tp) paste(L, trt, tp, sep = "_")
CONS <- c()
for (tp in TPS) {
  for (L in LINS) CONS[paste("own", L, tp, sep = "|")] <- sprintf("%s - %s", gl(L, "Induced", tp), gl(L, "Control", tp))
  for (p in PAIRS) CONS[paste("did", p[1], p[2], tp, sep = "|")] <-
    sprintf("(%s - %s) - (%s - %s)", gl(p[1], "Induced", tp), gl(p[1], "Control", tp), gl(p[2], "Induced", tp), gl(p[2], "Control", tp))
}

robust_voom <- function(idx) {
  y <- DGEList(cnt[, idx]); y <- calcNormFactors(y)
  g <- droplevels(cd$group[idx])
  design <- model.matrix(~ 0 + g); colnames(design) <- levels(g)
  v <- voom(y, design)
  fit <- lmFit(v, design)
  cm <- makeContrasts(contrasts = unname(CONS), levels = design); colnames(cm) <- names(CONS)
  f2 <- eBayes(contrasts.fit(fit, cm))
  lfc <- f2$coefficients
  pad <- apply(f2$p.value, 2, p.adjust, method = "BH")
  getv <- function(type, tp, L, M) {
    k1 <- paste(type, L, M, tp, sep = "|"); k2 <- paste(type, M, L, tp, sep = "|")
    if (k1 %in% colnames(lfc)) list(l = lfc[, k1], p = pad[, k1]) else list(l = -lfc[, k2], p = pad[, k2])
  }
  out <- matrix(FALSE, nrow(lfc), length(LINS), dimnames = list(rownames(lfc), LINS))
  for (L in LINS) {
    cnt_tp <- matrix(0L, nrow(lfc), 2)
    for (tp in TPS) {
      ok <- paste("own", L, tp, sep = "|")
      o <- lfc[, ok]; op <- pad[, ok]; s <- sign(o); s[s == 0] <- 1
      lr <- op < PARF$padj & abs(o) > PARF$lfc_own
      for (M in setdiff(LINS, L)) {
        d <- getv("did", tp, L, M)
        lr <- lr & d$p < PARF$padj & s * d$l > PARF$lfc_did
      }
      cnt_tp[, 1] <- cnt_tp[, 1] + (lr & s > 0)
      cnt_tp[, 2] <- cnt_tp[, 2] + (lr & s < 0)
    }
    out[, L] <- (cnt_tp[, 1] >= PARF$persist & cnt_tp[, 2] == 0) | (cnt_tp[, 2] >= PARF$persist & cnt_tp[, 1] == 0)
  }
  out
}

log_step(STEP, "Part A: full-data limma-voom ...")
full_voom <- robust_voom(seq_len(ncol(cnt)))
grp_idx <- split(seq_len(ncol(cnt)), cd$group)
freq <- matrix(0, nrow(cnt), length(LINS), dimnames = list(rownames(cnt), LINS))
for (b in seq_len(PARF$B)) {
  idx <- sort(unlist(lapply(grp_idx, function(ii) if (length(ii) > 2) sample(ii, length(ii) - 1) else ii)))
  freq <- freq + robust_voom(idx)
  if (b %% 10 == 0) log_step(STEP, sprintf("  subsample %d/%d", b, PARF$B))
}
freq <- freq / PARF$B

lrg <- J$lr_gene
stab <- bind_rows(lapply(LINS, function(L) {
  data.frame(ensembl_id = rownames(freq), symbol = sym_of(rownames(freq)), lineage = L,
             selection_freq = freq[, L], robust_voom_full = full_voom[, L], stringsAsFactors = FALSE)
})) %>%
  left_join(lrg %>% select(ensembl_id, lineage, robust_DESeq2 = robust, dir_LR, mean_did_min), by = c("ensembl_id", "lineage")) %>%
  mutate(robust_DESeq2 = ifelse(is.na(robust_DESeq2), FALSE, robust_DESeq2))
write.csv(stab %>% filter(robust_DESeq2 | robust_voom_full | selection_freq > 0),
          gzfile(file.path(OUT, "15F_selection_frequency.csv.gz")), row.names = FALSE)

stab_sum <- stab %>% group_by(lineage) %>%
  summarise(n_robust_DESeq2 = sum(robust_DESeq2), n_robust_voom = sum(robust_voom_full),
            n_both = sum(robust_DESeq2 & robust_voom_full),
            jaccard_methods = n_both / max(1, sum(robust_DESeq2 | robust_voom_full)),
            median_freq_DESeq2_robust = median(selection_freq[robust_DESeq2]),
            frac_freq_ge_0.8 = mean(selection_freq[robust_DESeq2] >= 0.8),
            frac_freq_ge_0.5 = mean(selection_freq[robust_DESeq2] >= 0.5), .groups = "drop")
write.csv(stab_sum, file.path(OUT, "15F_stability_summary.csv"), row.names = FALSE)
print(stab_sum)

panel_f <- file.path(CROSS_DATA, "15C", "15C_scorecard_panel.csv")
panel_stab <- NULL
if (file.exists(panel_f)) {
  pn <- read.csv(panel_f, stringsAsFactors = FALSE) %>% filter(module %in% LINS)
  panel_stab <- pn %>% select(module, symbol, ensembl_id, sgn) %>%
    left_join(stab %>% select(ensembl_id, lineage, selection_freq, robust_voom_full),
              by = c("ensembl_id", "module" = "lineage"))
  write.csv(panel_stab, file.path(OUT, "15F_panel_gene_stability.csv"), row.names = FALSE)
}

p1 <- stab %>% filter(robust_DESeq2) %>% mutate(lineage = factor(lineage, levels = LINS)) %>%
  ggplot(aes(selection_freq)) + geom_histogram(binwidth = 0.05, boundary = 0, fill = "grey40") +
  facet_wrap(~ lineage, scales = "free_y") + geom_vline(xintercept = 0.8, linetype = 2) +
  labs(x = sprintf("Selection frequency across %d leave-one-replicate-out subsamples (limma-voom)", PARF$B),
       y = "Robust lineage-resolving genes (DESeq2)") + theme15
save_cross_fig(p1, "15F_selection_frequency", FIG_SUB, width = 10, height = 3.6)

cellB <- tryCatch({
  if (!requireNamespace("msigdbr", quietly = TRUE)) stop("install.packages('msigdbr')")
  ms <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "C8"), error = function(e) NULL)
  if (is.null(ms) || !nrow(ms)) ms <- msigdbr::msigdbr(species = "Homo sapiens", category = "C8")
  UNIV <- unique(sym_of(GENES))
  SETS <- lapply(split(ms$gene_symbol, ms$gs_name), function(g) intersect(unique(g), UNIV))
  SETS <- SETS[lengths(SETS) >= 10]
  THEME <- c(Adipocyte = "ADIPOCYTE|ADIPO", Chondrocyte = "CHONDRO", Osteoblast = "OSTEOBLAST|OSTEOCYTE|OSTEO",
             Fibroblast = "FIBROBLAST", `Smooth muscle / pericyte` = "SMOOTH_MUSCLE|PERICYTE")
  TARGET <- c(Adi = "Adipocyte", Cho = "Chondrocyte", Ost = "Osteoblast")
  MODS <- list()
  for (L in LINS) {
    x <- lrg %>% filter(lineage == L, robust, dir_LR == "Up") %>% arrange(desc(mean_did_min))
    MODS[[paste(L, "lineage-contrast (all robust Up)")]] <- unique(x$symbol)
    MODS[[paste(L, sprintf("lineage-contrast (top %d)", PARF$top_n))]] <- unique(head(x$symbol, PARF$top_n))
    if (exists("pool_ens") && !is.null(pool_ens[[L]]))
      MODS[[paste(L, "control-referenced (METI-FS pool)")]] <- unique(sym_of(pool_ens[[L]]))
  }
  MODS <- lapply(MODS, function(s) intersect(s, UNIV))
  N <- length(UNIV)
  rows <- list()
  for (mn in names(MODS)) {
    h <- MODS[[mn]]; if (length(h) < 5) next
    k <- vapply(SETS, function(s) sum(s %in% h), integer(1)); m <- lengths(SETS)
    p <- phyper(k - 1, m, N - m, length(h), lower.tail = FALSE); padj <- p.adjust(p, "BH")
    for (th in names(THEME)) {
      w <- grepl(THEME[[th]], names(SETS))
      if (!any(w)) next
      i <- which(w)[which.min(p[w])]
      rows[[paste(mn, th)]] <- data.frame(module = mn, lineage = sub(" .*", "", mn), theme = th,
                                          on_target = TARGET[sub(" .*", "", mn)] == th, n_genes = length(h),
                                          n_sets_theme = sum(w), n_sets_padj05 = sum(padj[w] < 0.05),
                                          best_set = names(SETS)[i], k = k[i], fold = (k[i] / length(h)) / (m[i] / N),
                                          padj = padj[i])
    }
  }
  r <- bind_rows(rows)
  write.csv(r, file.path(OUT, "15F_celltype_signature_enrichment.csv"), row.names = FALSE)
  if (nrow(r)) {
    p2 <- r %>% mutate(score = pmin(-log10(padj), 20)) %>%
      ggplot(aes(theme, module, fill = score)) + geom_tile(colour = "white") +
      geom_text(aes(label = ifelse(padj < 0.05, sprintf("%.1fx", fold), "")), size = 2.6) +
      scale_fill_gradient(low = "white", high = "#B2182B", name = "-log10 padj") +
      labs(x = "MSigDB C8 cell-type signature theme (best set)", y = NULL) + theme15 +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
    save_cross_fig(p2, "15F_celltype_signatures", FIG_SUB, width = 9.5, height = 5)
  }
  r
}, error = function(e) { log_step(STEP, paste("Part B skipped:", e$message)); NULL })

sink(file.path(OUT, "15F_SUMMARY.txt"))
cat("15F summary\n---\n\nPart A: subsampling stability (B =", PARF$B, ")\n"); print(as.data.frame(stab_sum))
if (!is.null(panel_stab)) { cat("\nPanel genes:\n"); print(panel_stab) }
if (!is.null(cellB)) { cat("\nPart B: cell-type signature enrichment\n"); print(cellB, row.names = FALSE) }
sink()
log_step(STEP, "15F done")
