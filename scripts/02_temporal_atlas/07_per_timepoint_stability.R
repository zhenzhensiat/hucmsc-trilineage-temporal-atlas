# Per-time-point replicate-subsample selection frequency using limma-voom.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(limma); library(edgeR) })
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15M"
OUT <- file.path(CROSS_DATA, "15M"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PAR <- list(B = 50, padj = 0.05, lfc_own = 1, lfc_did = 1, seed = 20261115)
set.seed(PAR$seed)
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d"); PAIRS <- list(c("Adi","Ost"), c("Adi","Cho"), c("Ost","Cho"))

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
cd <- J$coldata; SYM <- J$SYM; cnt <- DESeq2::counts(J$dds)
gl <- function(L, trt, tp) paste(L, trt, tp, sep = "_")
CONS <- c()
for (tp in TPS) {
  for (L in LINS) CONS[paste("own", L, tp, sep = "|")] <- sprintf("%s - %s", gl(L,"Induced",tp), gl(L,"Control",tp))
  for (p in PAIRS) CONS[paste("did", p[1], p[2], tp, sep = "|")] <-
    sprintf("(%s - %s) - (%s - %s)", gl(p[1],"Induced",tp), gl(p[1],"Control",tp), gl(p[2],"Induced",tp), gl(p[2],"Control",tp))
}

lr_tp <- function(idx) {
  y <- DGEList(cnt[, idx]); y <- calcNormFactors(y)
  g <- droplevels(cd$group[idx]); design <- model.matrix(~ 0 + g); colnames(design) <- levels(g)
  v <- voom(y, design); fit <- lmFit(v, design)
  cm <- makeContrasts(contrasts = unname(CONS), levels = design); colnames(cm) <- names(CONS)
  f2 <- eBayes(contrasts.fit(fit, cm))
  lfc <- f2$coefficients; pad <- apply(f2$p.value, 2, p.adjust, method = "BH")
  arr <- array(FALSE, dim = c(nrow(lfc), length(LINS), length(TPS)),
               dimnames = list(rownames(lfc), LINS, TPS))
  for (L in LINS) for (tp in TPS) {
    ok <- paste("own", L, tp, sep = "|"); o <- lfc[, ok]; op <- pad[, ok]
    s <- sign(o); s[s == 0] <- 1
    lr <- op < PAR$padj & abs(o) > PAR$lfc_own
    for (M in setdiff(LINS, L)) {
      k1 <- paste("did", L, M, tp, sep = "|"); k2 <- paste("did", M, L, tp, sep = "|")
      if (k1 %in% colnames(lfc)) { d <- lfc[, k1]; dp <- pad[, k1] } else { d <- -lfc[, k2]; dp <- pad[, k2] }
      lr <- lr & dp < PAR$padj & s * d > PAR$lfc_did
    }
    arr[, L, tp] <- lr
  }
  arr
}

log_step(STEP, "full-data LR calls ...")
full <- lr_tp(seq_len(ncol(cnt)))
freq <- array(0, dim = dim(full), dimnames = dimnames(full))
grp_idx <- split(seq_len(ncol(cnt)), cd$group)
for (b in seq_len(PAR$B)) {
  idx <- sort(unlist(lapply(grp_idx, function(ii) if (length(ii) > 2) sample(ii, length(ii) - 1) else ii)))
  freq <- freq + lr_tp(idx)
  if (b %% 10 == 0) log_step(STEP, sprintf("  subsample %d/%d", b, PAR$B))
}
freq <- freq / PAR$B

sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
out <- bind_rows(lapply(LINS, function(L) bind_rows(lapply(TPS, function(tp) data.frame(
  ensembl_id = dimnames(freq)[[1]], symbol = sym_of(dimnames(freq)[[1]]), lineage = L, time = tp,
  selection_freq_tp = freq[, L, tp], lr_full = full[, L, tp], stringsAsFactors = FALSE)))))
out <- out %>% filter(lr_full | selection_freq_tp > 0)
write.csv(out, gzfile(file.path(OUT, "15M_per_timepoint_selection_freq.csv.gz")), row.names = FALSE)

summ <- out %>% group_by(lineage, time) %>%
  summarise(n_lr_full = sum(lr_full), n_freq_ge_0.8 = sum(selection_freq_tp >= 0.8 & lr_full),
            median_freq = median(selection_freq_tp[lr_full], na.rm = TRUE), .groups = "drop") %>%
  mutate(time = factor(time, levels = TPS)) %>% arrange(lineage, time)
write.csv(summ, file.path(OUT, "15M_summary.csv"), row.names = FALSE)

sink(file.path(OUT, "15M_SUMMARY.txt"))
cat("15M per-timepoint subsection stability\n---\n\n")
print(as.data.frame(summ), row.names = FALSE)
sink()
log_step(STEP, "15M done")
