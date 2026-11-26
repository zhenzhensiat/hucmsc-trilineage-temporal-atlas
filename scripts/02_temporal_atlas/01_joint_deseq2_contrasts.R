# Joint 84-library DESeq2 model, DiD contrasts, lineage-resolving calls, and variance partition.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})
select <- dplyr::select
filter <- dplyr::filter

STEP    <- "15A"
FIG_SUB <- "15A_LineageContrast"
OUT     <- file.path(CROSS_DATA, "15A")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PAR15 <- list(
  padj        = 0.05,
  lfc_own     = 1,
  lfc_did     = 1,
  lfc_dir     = 1,
  persist_min = 2,
  shrink      = TRUE,
  n_boot      = 1000,
  focus_tp    = "14d",
  universe    = "union",
  seed        = 20261115
)
set.seed(PAR15$seed)

LIN  <- c(Adi = "AdipoMSC", Ost = "OstMSC", Cho = "ChoMSC")
LINS <- names(LIN)
TPS  <- c("4d", "7d", "14d", "21d")
PAIRS <- list(c("Adi", "Ost"), c("Adi", "Cho"), c("Ost", "Cho"))
LIN_LABEL <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")
LIN_COL   <- c(Adi = "#E64B35", Ost = "#4DBBD5", Cho = "#00A087")

DO_SHRINK <- PAR15$shrink && requireNamespace("ashr", quietly = TRUE)
log_step(STEP, sprintf("Joint tri-lineage contrast model (shrink=%s)", DO_SHRINK))
if (PAR15$shrink && !DO_SHRINK)
  log_step(STEP, "ashr not installed; using unshrunken MLE log2FC for ranking")

pz <- function(p) { p[is.na(p)] <- 1; p }

cnt_l <- tpm_l <- si_l <- sym_l <- wald_l <- inter_l <- list()
for (lin in LINS) {
  d  <- file.path(BASE_DIR, LIN[[lin]], "data")
  si <- readRDS(file.path(d, "sample_info.rds"))
  dr <- readRDS(file.path(d, "deg_results.rds"))
  inter_l[[lin]] <- rownames(readRDS(file.path(d, "counts_filtered.rds")))
  if (PAR15$universe == "union") {
    rd <- file.path(BASE_DIR, LIN[[lin]], "data_raw")
    fc <- list.files(rd, pattern = "_all_counts_with_order\\.tsv$", full.names = TRUE)[1]
    ft <- list.files(rd, pattern = "_all_tpm\\.tsv$", full.names = TRUE)[1]
    if (is.na(fc) || is.na(ft)) stop("Raw count/TPM files not found in: ", rd)
    cn <- read.delim(fc, row.names = 1, check.names = FALSE)
    tp <- read.delim(ft, row.names = 1, check.names = FALSE)
  } else {
    cn <- readRDS(file.path(d, "counts_filtered.rds"))
    tp <- readRDS(file.path(d, "tpm_filtered.rds"))
  }
  ga <- tryCatch(readRDS(file.path(d, "gene_annotation.rds")), error = function(e) NULL)
  cn <- as.matrix(cn[, rownames(si)])
  tp <- as.matrix(tp[, rownames(si)])
  new <- paste0(lin, "_", rownames(si))
  colnames(cn) <- new
  colnames(tp) <- new
  si2 <- data.frame(sample    = new,
                    Lineage   = lin,
                    Treatment = as.character(si$Treatment),
                    Time      = as.character(si$Time),
                    stringsAsFactors = FALSE)
  rownames(si2) <- new
  cnt_l[[lin]]  <- cn
  tpm_l[[lin]]  <- tp
  si_l[[lin]]   <- si2
  sym_l[[lin]]  <- if (!is.null(ga) && all(c("ensembl_gene_id", "hgnc_symbol") %in% colnames(ga)))
    data.frame(ensembl_id = ga$ensembl_gene_id, hgnc_symbol = ga$hgnc_symbol, stringsAsFactors = FALSE) else
    dr$lrt_interaction[, c("ensembl_id", "hgnc_symbol")]
  wald_l[[lin]] <- dr$wald_by_time
  log_step(STEP, sprintf("  %s: %d samples x %d genes", lin, ncol(cn), nrow(cn)))
}

common <- Reduce(intersect, lapply(cnt_l, rownames))
cnt <- do.call(cbind, lapply(cnt_l, function(m) m[common, , drop = FALSE]))
tpm <- do.call(cbind, lapply(tpm_l, function(m) m[common, , drop = FALSE]))
cd  <- do.call(rbind, si_l)
rownames(cd) <- cd$sample
cnt <- cnt[, rownames(cd)]
tpm <- tpm[, rownames(cd)]
storage.mode(cnt) <- "double"
storage.mode(tpm) <- "double"
cnt <- round(cnt)
grp0 <- paste(cd$Lineage, cd$Treatment, cd$Time, sep = "_")
if (PAR15$universe == "union") {
  keep <- if (requireNamespace("edgeR", quietly = TRUE)) edgeR::filterByExpr(cnt, group = grp0) else rowSums(cnt >= 10) >= 3
} else keep <- rowSums(cnt) > 0
cnt <- cnt[keep, ]
tpm <- tpm[keep, ]
INTER_V1 <- Reduce(intersect, inter_l)
log_step(STEP, sprintf("Merged: %d genes x %d samples (universe = %s; %d of them were in the v1 intersection of %d)",
                       nrow(cnt), ncol(cnt), PAR15$universe, sum(rownames(cnt) %in% INTER_V1), length(INTER_V1)))

sym_df <- do.call(rbind, sym_l)
sym_df <- sym_df[!duplicated(sym_df$ensembl_id), ]
SYM <- setNames(sym_df$hgnc_symbol, sym_df$ensembl_id)
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
ens_of <- function(s) {
  hit <- names(SYM)[match(s, SYM)]
  setNames(hit, s)
}

cd$Lineage   <- factor(cd$Lineage, levels = LINS)
cd$Treatment <- factor(cd$Treatment, levels = c("Control", "Induced"))
cd$Time      <- factor(cd$Time, levels = TPS)
cd$group     <- factor(paste(cd$Lineage, cd$Treatment, cd$Time, sep = "_"))
print(table(cd$Lineage, cd$Treatment))
stopifnot(nlevels(cd$group) == 24)

log_step(STEP, "Fitting joint DESeq2 (~0 + group, 24 groups) ...")
dds <- DESeqDataSetFromMatrix(countData = cnt, colData = cd, design = ~ 0 + group)
dds <- DESeq(dds, quiet = TRUE)
RN  <- resultsNames(dds)
log_step(STEP, sprintf("  resultsNames: %d coefficients", length(RN)))

gname <- function(L, trt, tp) paste0("group", L, "_", trt, "_", tp)
cvec <- function(pos, neg) {
  nm <- c(pos, neg)
  miss <- nm[!nm %in% RN]
  if (length(miss)) stop("Contrast coefficient missing: ", paste(miss, collapse = ", "))
  v <- setNames(rep(0, length(RN)), RN)
  for (p in pos) v[p] <- v[p] + 1
  for (n in neg) v[n] <- v[n] - 1
  unname(v)
}
key <- function(type, tp, A, B = "NA") paste(type, tp, A, B, sep = "|")

run_contrast <- function(pos, neg) {
  v   <- cvec(pos, neg)
  res <- results(dds, contrast = v, alpha = PAR15$padj)
  out <- data.frame(ensembl_id = rownames(res),
                    log2FC     = res$log2FoldChange,
                    lfcSE      = res$lfcSE,
                    stat       = res$stat,
                    pvalue     = res$pvalue,
                    padj       = pz(res$padj),
                    stringsAsFactors = FALSE)
  out$log2FC_shr <- out$log2FC
  if (DO_SHRINK) {
    sh <- tryCatch(lfcShrink(dds, contrast = v, res = res, type = "ashr", quiet = TRUE),
                   error = function(e) { log_step(STEP, paste("  ashr failed:", e$message)); NULL })
    if (!is.null(sh)) out$log2FC_shr <- sh$log2FoldChange
  }
  out$log2FC[is.na(out$log2FC)]         <- 0
  out$log2FC_shr[is.na(out$log2FC_shr)] <- 0
  out
}

CT <- list()
for (tp in TPS) {
  log_step(STEP, sprintf("  Contrasts at %s ...", tp))
  for (L in LINS) {
    CT[[key("own", tp, L)]] <- run_contrast(gname(L, "Induced", tp), gname(L, "Control", tp))
  }
  for (pr in PAIRS) {
    A <- pr[1]; B <- pr[2]
    CT[[key("did", tp, A, B)]] <- run_contrast(c(gname(A, "Induced", tp), gname(B, "Control", tp)),
                                               c(gname(A, "Control", tp), gname(B, "Induced", tp)))
    CT[[key("dir", tp, A, B)]] <- run_contrast(gname(A, "Induced", tp), gname(B, "Induced", tp))
    CT[[key("ctl", tp, A, B)]] <- run_contrast(gname(A, "Control", tp), gname(B, "Control", tp))
  }
}
GENES <- rownames(dds)
stopifnot(all(vapply(CT, function(x) identical(x$ensembl_id, GENES), logical(1))))

pair_vals <- function(type, tp, L, M) {
  k1 <- key(type, tp, L, M); k2 <- key(type, tp, M, L)
  if (!is.null(CT[[k1]])) {
    x <- CT[[k1]]; return(list(lfc = x$log2FC, shr = x$log2FC_shr, padj = x$padj))
  }
  x <- CT[[k2]]
  list(lfc = -x$log2FC, shr = -x$log2FC_shr, padj = x$padj)
}

long <- bind_rows(lapply(names(CT), function(k) {
  p <- strsplit(k, "|", fixed = TRUE)[[1]]
  x <- CT[[k]]
  data.frame(type = p[1], time = p[2], A = p[3], B = ifelse(p[4] == "NA", NA, p[4]),
             ensembl_id = x$ensembl_id, symbol = sym_of(x$ensembl_id),
             log2FC = x$log2FC, log2FC_shr = x$log2FC_shr, lfcSE = x$lfcSE,
             pvalue = x$pvalue, padj = x$padj, stringsAsFactors = FALSE)
}))
write.csv(long, gzfile(file.path(OUT, "15A_all_contrasts_long.csv.gz")), row.names = FALSE)
log_step(STEP, sprintf("Saved long contrast table: %d rows", nrow(long)))

qc_rows <- list()
for (L in LINS) for (tp in TPS) {
  w <- wald_l[[L]][[tp]]
  if (is.null(w)) {
    nm <- names(wald_l[[L]])[grepl(paste0("(^|_)", tp, "$"), names(wald_l[[L]]))]
    if (length(nm)) w <- wald_l[[L]][[nm[1]]]
  }
  if (is.null(w)) next
  j <- CT[[key("own", tp, L)]]
  m <- match(j$ensembl_id, w$ensembl_id)
  ok <- !is.na(m) & is.finite(w$log2FoldChange[m])
  qc_rows[[length(qc_rows) + 1]] <- data.frame(
    lineage = L, time = tp, n = sum(ok),
    pearson_r = cor(j$log2FC[ok], w$log2FoldChange[m][ok]),
    n_DEG_joint  = sum(j$padj < PAR15$padj & abs(j$log2FC) > PAR15$lfc_own),
    n_DEG_single = sum(pz(w$padj) < PAR15$padj & abs(w$log2FoldChange) > PAR15$lfc_own, na.rm = TRUE))
}
qc_joint <- bind_rows(qc_rows)
write.csv(qc_joint, file.path(OUT, "15A_QC_joint_vs_single_model.csv"), row.names = FALSE)
log_step(STEP, sprintf("QC joint vs single: min r = %.3f", min(qc_joint$pearson_r)))

ctl_qc <- bind_rows(lapply(TPS, function(tp) bind_rows(lapply(PAIRS, function(pr) {
  x <- CT[[key("ctl", tp, pr[1], pr[2])]]
  data.frame(time = tp, pair = paste(pr, collapse = "-"),
             n_diff = sum(x$padj < PAR15$padj & abs(x$log2FC) > 1),
             median_abs_lfc = median(abs(x$log2FC)))
}))))
write.csv(ctl_qc, file.path(OUT, "15A_QC_control_series_batch.csv"), row.names = FALSE)
log_step(STEP, sprintf("Control-series differences (|LFC|>1, padj<0.05): median %d genes per pair/time",
                       as.integer(median(ctl_qc$n_diff))))

lr_list <- list()
for (tp in TPS) for (L in LINS) {
  others <- setdiff(LINS, L)
  own <- CT[[key("own", tp, L)]]
  s <- sign(own$log2FC); s[s == 0] <- 1
  own_sig <- own$padj < PAR15$padj & abs(own$log2FC) > PAR15$lfc_own
  did_ok <- rep(TRUE, length(GENES)); dir_ok <- rep(TRUE, length(GENES))
  did_min <- rep(Inf, length(GENES)); dir_min <- rep(Inf, length(GENES))
  for (M in others) {
    d  <- pair_vals("did", tp, L, M)
    di <- pair_vals("dir", tp, L, M)
    did_ok  <- did_ok & d$padj < PAR15$padj & s * d$lfc > PAR15$lfc_did
    dir_ok  <- dir_ok & di$padj < PAR15$padj & s * di$lfc > PAR15$lfc_dir
    did_min <- pmin(did_min, s * d$shr)
    dir_min <- pmin(dir_min, s * di$shr)
  }
  oth <- sapply(others, function(M) CT[[key("own", tp, M)]]$log2FC_shr)
  SI  <- s * own$log2FC_shr - apply(s * oth, 1, max)
  lr_list[[paste(tp, L)]] <- data.frame(
    ensembl_id = GENES, lineage = L, time = tp, direction = ifelse(s > 0, "Up", "Down"),
    own_lfc = own$log2FC, own_lfc_shr = own$log2FC_shr, own_padj = own$padj, own_sig = own_sig,
    did_min = did_min, dir_min = dir_min, SI = SI,
    LR_did = own_sig & did_ok, LR_strict = own_sig & did_ok & dir_ok,
    stringsAsFactors = FALSE)
}
lr_long <- bind_rows(lr_list)
lr_long$symbol <- sym_of(lr_long$ensembl_id)

grp_mean_tpm <- function(L, trt, tps = TPS) {
  idx <- which(cd$Lineage == L & cd$Treatment == trt & cd$Time %in% tps)
  rowMeans(tpm[, idx, drop = FALSE])
}
tpm_ind <- sapply(LINS, function(L) grp_mean_tpm(L, "Induced"))
tpm_ctl <- sapply(LINS, function(L) grp_mean_tpm(L, "Control"))

find_file <- function(pattern) {
  f <- list.files(CROSS_DATA, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (!length(f)) f <- list.files(BASE_DIR, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(f)) f[1] else NA_character_
}
f12g <- find_file("^12G_shared_402_direction\\.csv$")
core <- if (!is.na(f12g)) read.csv(f12g, stringsAsFactors = FALSE) else NULL
core_up   <- if (!is.null(core)) core$ensembl_id[core$category == "All Up"]   else character(0)
core_down <- if (!is.null(core)) core$ensembl_id[core$category == "All Down"] else character(0)
core_all  <- if (!is.null(core)) core$ensembl_id else character(0)
log_step(STEP, sprintf("Shared core loaded: %s (Up %d / Down %d)", ifelse(is.na(f12g), "NOT FOUND", basename(f12g)),
                       length(core_up), length(core_down)))

GC_GENES <- c("FKBP5", "TSC22D3", "ZBTB16", "PER1", "KLF15", "KLF9", "DUSP1", "SGK1", "GLUL",
              "ERRFI1", "CEBPD", "MT2A", "PDK4", "CRISPLD2", "SAA1", "SAA2", "METTL7A", "ALOX15B",
              "ADH1B", "ANGPTL4", "IRS2", "TFCP2L1", "CIDEC", "SLC19A2")
HYPOXIA_3D <- c("VEGFA", "PGK1", "SLC2A1", "CA9", "BNIP3", "LDHA", "P4HA1", "P4HA2", "ADM", "NDRG1",
                "ANKRD37", "EGLN3", "PDK1", "ENO1", "ALDOA", "HK2", "PFKFB3", "LOX", "ANGPTL4", "BHLHE40")

lr_gene <- lr_long %>%
  group_by(ensembl_id, symbol, lineage) %>%
  summarise(
    n_tp_LR_strict = sum(LR_strict),
    n_tp_LR_did    = sum(LR_did),
    tp_LR_did      = paste(time[LR_did], collapse = ";"),
    dir_LR         = paste(unique(direction[LR_did]), collapse = ";"),
    max_SI         = suppressWarnings(max(SI[LR_did])),
    mean_did_min   = ifelse(any(LR_did), mean(did_min[LR_did]), NA_real_),
    mean_dir_min   = ifelse(any(LR_did), mean(dir_min[LR_did]), NA_real_),
    n_tp_own_sig   = sum(own_sig),
    .groups = "drop") %>%
  mutate(max_SI = ifelse(is.finite(max_SI), max_SI, NA_real_),
         robust = n_tp_LR_did >= PAR15$persist_min & !grepl(";", dir_LR))
lr_gene$TPM_induced_target <- tpm_ind[cbind(match(lr_gene$ensembl_id, GENES), match(lr_gene$lineage, LINS))]
lr_gene$TPM_control_target <- tpm_ctl[cbind(match(lr_gene$ensembl_id, GENES), match(lr_gene$lineage, LINS))]
gi <- match(lr_gene$ensembl_id, GENES)
lr_gene$TPM_induced_max_other <- NA_real_
for (L in LINS) {
  r <- which(lr_gene$lineage == L)
  lr_gene$TPM_induced_max_other[r] <- apply(tpm_ind[gi[r], setdiff(LINS, L), drop = FALSE], 1, max)
}
lr_gene <- lr_gene %>%
  mutate(in_v1_intersection = ensembl_id %in% INTER_V1,
         in_shared_core = ensembl_id %in% core_all,
         GC_responsive  = symbol %in% GC_GENES,
         hypoxia_3D     = symbol %in% HYPOXIA_3D,
         qPCR_detectable = ifelse(dir_LR == "Down", TPM_control_target >= 10, TPM_induced_target >= 10))
lr_hit <- lr_gene %>% filter(n_tp_LR_did > 0) %>%
  arrange(lineage, desc(robust), desc(n_tp_LR_strict), desc(n_tp_LR_did), desc(mean_did_min))
write.csv(lr_hit, file.path(OUT, "15A_lineage_resolving_genes.csv"), row.names = FALSE)
write.csv(lr_long %>% filter(LR_did | own_sig),
          gzfile(file.path(OUT, "15A_LR_by_time_long.csv.gz")), row.names = FALSE)

lr_count <- lr_long %>% group_by(lineage, time, direction) %>%
  summarise(n_LR_did = sum(LR_did), n_LR_strict = sum(LR_strict), n_own_DEG = sum(own_sig), .groups = "drop") %>%
  mutate(frac_DEG_resolving = n_LR_did / pmax(n_own_DEG, 1))
write.csv(lr_count, file.path(OUT, "15A_LR_counts_by_time.csv"), row.names = FALSE)

lr_robust_sum <- lr_gene %>% group_by(lineage) %>%
  summarise(n_any_LR = sum(n_tp_LR_did > 0), n_robust = sum(robust),
            n_robust_strict = sum(robust & n_tp_LR_strict >= PAR15$persist_min),
            n_robust_up_detectable = sum(robust & dir_LR == "Up" & qPCR_detectable),
            n_robust_in_core = sum(robust & in_shared_core),
            n_robust_hypoxia3D = sum(robust & hypoxia_3D),
            n_robust_new_in_union = sum(robust & !in_v1_intersection), .groups = "drop")
write.csv(lr_robust_sum, file.path(OUT, "15A_LR_robust_summary.csv"), row.names = FALSE)
log_step(STEP, "Robust LR genes per lineage:")
print(lr_robust_sum)

cat_rows <- list(); vp_rows <- list()
for (tp in TPS) {
  x   <- sapply(LINS, function(L) CT[[key("own", tp, L)]]$log2FC_shr)
  xm  <- sapply(LINS, function(L) CT[[key("own", tp, L)]]$log2FC)
  sig <- sapply(LINS, function(L) { o <- CT[[key("own", tp, L)]]; o$padj < PAR15$padj & abs(o$log2FC) > PAR15$lfc_own })
  u   <- rowSums(sig) > 0
  nsig <- rowSums(sig)
  opp <- rep(FALSE, length(GENES)); graded <- rep(FALSE, length(GENES))
  for (pr in PAIRS) {
    a <- pr[1]; b <- pr[2]
    both <- sig[, a] & sig[, b]
    opp  <- opp | (both & sign(xm[, a]) != sign(xm[, b]))
    d <- pair_vals("did", tp, a, b)
    graded <- graded | (both & d$padj < PAR15$padj & abs(d$lfc) > PAR15$lfc_did)
  }
  lr_tp <- sapply(LINS, function(L) lr_list[[paste(tp, L)]]$LR_did)
  cat_g <- ifelse(!u, NA,
           ifelse(opp, "Opposite",
           ifelse(nsig >= 2 & graded, "Shared, unequal amplitude",
           ifelse(nsig >= 2, "Shared, equal amplitude",
           ifelse(rowSums(lr_tp) > 0, "Exclusive (lineage-resolving)", "Single, not resolving")))))
  cat_rows[[tp]] <- data.frame(time = tp, category = cat_g[u])

  vp_one <- function(cols, idx) {
    xx <- x[idx, cols, drop = FALSE]
    m  <- rowMeans(xx)
    ssh <- length(cols) * sum(m^2); ssp <- sum((xx - m)^2)
    ssh / (ssh + ssp)
  }
  sets <- c(list(All = LINS), lapply(PAIRS, function(p) p))
  names(sets) <- c("All three", sapply(PAIRS, paste, collapse = "-"))
  for (nm in names(sets)) {
    cols <- sets[[nm]]
    idx  <- which(rowSums(sig[, cols, drop = FALSE]) > 0)
    est  <- vp_one(cols, idx)
    bs   <- replicate(PAR15$n_boot, vp_one(cols, sample(idx, replace = TRUE)))
    r    <- if (length(cols) == 2) cor(x[idx, cols[1]], x[idx, cols[2]]) else NA
    vp_rows[[paste(tp, nm)]] <- data.frame(time = tp, set = nm, n_genes = length(idx),
                                           shared_fraction = est,
                                           ci_low = quantile(bs, 0.025), ci_high = quantile(bs, 0.975),
                                           pearson_r = r)
  }
}
cat_df <- bind_rows(cat_rows)
cat_df <- as.data.frame(cat_df, stringsAsFactors = FALSE)
cat_df$time     <- as.character(cat_df$time)
cat_df$category <- as.character(cat_df$category)
cat_sum <- cat_df %>% group_by(time, category) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(time) %>% mutate(frac = n / sum(n)) %>% ungroup()
vp_df <- bind_rows(vp_rows); rownames(vp_df) <- NULL
write.csv(cat_sum, file.path(OUT, "15A_gene_category_by_time.csv"), row.names = FALSE)
write.csv(vp_df, file.path(OUT, "15A_variance_partition.csv"), row.names = FALSE)
log_step(STEP, "Shared-variance fraction (all three lineages):")
print(vp_df %>% filter(set == "All three") %>% select(time, n_genes, shared_fraction, ci_low, ci_high))

CANON <- list(
  Adi = c("PPARG", "CEBPA", "FABP4", "ADIPOQ", "LPL", "PLIN1", "PLIN4", "LEP", "CIDEC", "CFD", "LIPE"),
  Ost = c("RUNX2", "SP7", "ALPL", "BGLAP", "SPP1", "IBSP", "COL1A1", "DLX5", "MSX2", "PHEX", "DMP1"),
  Cho = c("SOX9", "SOX5", "SOX6", "ACAN", "COL2A1", "COL9A1", "COL10A1", "COL11A1", "COMP", "PRG4", "MATN3"))
mk_rows <- list()
for (tgt in LINS) for (g in CANON[[tgt]]) {
  e <- ens_of(g)
  if (is.na(e) || !e %in% GENES) {
    mk_rows[[paste(tgt, g)]] <- data.frame(marker = g, target = tgt, ensembl_id = NA_character_, in_data = FALSE)
    next
  }
  mrows <- lr_long[lr_long$ensembl_id == e, ]
  tg  <- mrows[mrows$lineage == tgt, ]
  ot  <- mrows[mrows$lineage != tgt, ]
  mk_rows[[paste(tgt, g)]] <- data.frame(
    marker = g, target = tgt, ensembl_id = e, in_data = TRUE,
    n_tp_up_target      = sum(tg$own_sig & tg$own_lfc > 0),
    n_tp_LR_did_target  = sum(tg$LR_did & tg$direction == "Up"),
    n_tp_LR_strict_target = sum(tg$LR_strict & tg$direction == "Up"),
    n_tp_up_other       = sum(ot$own_sig & ot$own_lfc > 0),
    mean_lfc_target     = mean(tg$own_lfc_shr),
    mean_lfc_other_max  = max(tapply(ot$own_lfc_shr, ot$lineage, mean)),
    TPM_induced_target  = tpm_ind[e, tgt])
}
mk <- bind_rows(mk_rows) %>%
  mutate(verdict = case_when(
    !in_data ~ "not quantified",
    n_tp_LR_did_target >= PAR15$persist_min ~ "lineage-resolving (>=2 tp)",
    n_tp_LR_did_target == 1 ~ "lineage-resolving (1 tp)",
    n_tp_up_target > 0 & n_tp_up_other > 0 ~ "induced but shared",
    n_tp_up_target > 0 ~ "induced, not significantly specific",
    TRUE ~ "not induced"))
write.csv(mk, file.path(OUT, "15A_canonical_marker_resolving_status.csv"), row.names = FALSE)
log_step(STEP, "Canonical marker verdicts:")
print(table(mk$target, mk$verdict))

theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(),
                                            strip.background = element_rect(fill = "grey95"))

pa <- lr_count %>%
  mutate(time = factor(time, levels = TPS), lineage = factor(LIN_LABEL[lineage], levels = LIN_LABEL),
         n_signed = ifelse(direction == "Up", n_LR_did, -n_LR_did)) %>%
  ggplot(aes(time, n_signed, fill = direction)) +
  geom_col(width = 0.7) + geom_hline(yintercept = 0, linewidth = 0.3) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_fill_manual(values = c(Up = "#B2182B", Down = "#2166AC")) +
  labs(x = NULL, y = "Lineage-resolving genes\n(DiD vs both other lineages)", fill = NULL) + theme15

pb <- vp_df %>% mutate(time = factor(time, levels = TPS)) %>%
  ggplot(aes(time, shared_fraction, colour = set, group = set)) +
  geom_line() + geom_point() + geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.1) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = NULL, y = "Response variance shared\nacross lineages", colour = NULL) + theme15

pc <- cat_sum %>% mutate(time = factor(time, levels = TPS)) %>%
  ggplot(aes(time, frac, fill = category)) + geom_col(width = 0.7) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Shared, equal amplitude" = "grey70", "Shared, unequal amplitude" = "#FDB863",
                               "Exclusive (lineage-resolving)" = "#5E3C99", "Single, not resolving" = "#B2ABD2",
                               "Opposite" = "#E66101")) +
  labs(x = NULL, y = "DEGs (any lineage)", fill = NULL) + theme15
p_abc <- pa / (pb | pc) + plot_annotation(tag_levels = "a")
save_cross_fig(p_abc, "15A_LR_counts_shared_fraction", FIG_SUB, width = 11, height = 7.5)

ftp <- PAR15$focus_tp
sc_rows <- lapply(LINS, function(L) {
  o  <- CT[[key("own", ftp, L)]]$log2FC_shr
  ot <- sapply(setdiff(LINS, L), function(M) CT[[key("own", ftp, M)]]$log2FC_shr)
  lr <- lr_list[[paste(ftp, L)]]
  data.frame(lineage = LIN_LABEL[L], own = o, other_max = apply(ot, 1, max), other_min = apply(ot, 1, min),
             LR = ifelse(lr$LR_strict, "LR strict", ifelse(lr$LR_did, "LR (DiD)", "other")),
             symbol = sym_of(GENES), is_marker = sym_of(GENES) %in% CANON[[L]])
})
sc <- bind_rows(sc_rows) %>% mutate(lineage = factor(lineage, levels = LIN_LABEL),
                                    other_ref = ifelse(own >= 0, other_max, other_min))
pd <- ggplot(sc, aes(other_ref, own)) +
  geom_point(data = subset(sc, LR == "other"), colour = "grey80", size = 0.4) +
  geom_point(data = subset(sc, LR != "other"), aes(colour = LR), size = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
  geom_point(data = subset(sc, is_marker), shape = 21, fill = "gold", size = 2) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_colour_manual(values = c("LR strict" = "#5E3C99", "LR (DiD)" = "#B2ABD2")) +
  labs(x = sprintf("Closest other lineage, log2FC vs control (%s)", ftp),
       y = sprintf("This lineage, log2FC vs control (%s)", ftp), colour = NULL,
       caption = "gold = canonical markers of this lineage") + theme15
if (requireNamespace("ggrepel", quietly = TRUE)) {
  pd <- pd + ggrepel::geom_text_repel(data = subset(sc, is_marker), aes(label = symbol), size = 2.6,
                                      max.overlaps = 30, min.segment.length = 0)
}
save_cross_fig(pd, sprintf("15A_specificity_scatter_%s", ftp), FIG_SUB, width = 12, height = 4.6)

top_ids <- lr_hit %>% filter(robust) %>% group_by(lineage) %>%
  arrange(desc(n_tp_LR_strict), desc(mean_did_min), .by_group = TRUE) %>% slice_head(n = 15) %>% ungroup() %>%
  arrange(factor(lineage, levels = LINS), desc(n_tp_LR_strict), desc(mean_did_min))
if (nrow(top_ids) > 0 && requireNamespace("pheatmap", quietly = TRUE)) {
  hidx <- match(top_ids$ensembl_id, GENES)
  mat <- do.call(cbind, lapply(LINS, function(L) {
    m <- sapply(TPS, function(tp) CT[[key("own", tp, L)]]$log2FC_shr[hidx])
    if (is.null(dim(m))) m <- matrix(m, nrow = length(hidx))
    colnames(m) <- paste(L, TPS)
    m
  }))
  rownames(mat) <- make.unique(top_ids$symbol)
  lim <- max(3, quantile(abs(mat), 0.98, na.rm = TRUE))
  ann_r <- data.frame(Module = LIN_LABEL[top_ids$lineage], row.names = rownames(mat))
  ann_c <- data.frame(Lineage = LIN_LABEL[rep(LINS, each = length(TPS))], row.names = colnames(mat))
  out_dir <- file.path(CROSS_FIG, FIG_SUB); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  for (ext in c("pdf", "png")) {
    fn <- file.path(out_dir, paste0("15A_top_LR_heatmap.", ext))
    pheatmap::pheatmap(mat, cluster_rows = FALSE, cluster_cols = FALSE,
                       color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
                       breaks = seq(-lim, lim, length.out = 102),
                       annotation_row = ann_r, annotation_col = ann_c,
                       annotation_colors = list(Module = setNames(LIN_COL, LIN_LABEL), Lineage = setNames(LIN_COL, LIN_LABEL)),
                       gaps_col = c(4, 8), gaps_row = cumsum(table(factor(top_ids$lineage, levels = LINS)))[1:2],
                       fontsize_row = 7, filename = fn, width = 7, height = max(5, 0.16 * nrow(mat) + 2))
  }
}

pf <- mk %>% filter(in_data) %>%
  mutate(target = factor(LIN_LABEL[target], levels = LIN_LABEL),
         verdict = factor(verdict, levels = c("lineage-resolving (>=2 tp)", "lineage-resolving (1 tp)",
                                              "induced but shared", "induced, not significantly specific", "not induced"))) %>%
  ggplot(aes(mean_lfc_other_max, mean_lfc_target, fill = verdict)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
  geom_point(shape = 21, size = 2.6) + facet_wrap(~ target, nrow = 1) +
  scale_fill_manual(values = c("lineage-resolving (>=2 tp)" = "#5E3C99", "lineage-resolving (1 tp)" = "#B2ABD2",
                               "induced but shared" = "#FDB863", "induced, not significantly specific" = "#FEE0B6",
                               "not induced" = "grey85"), drop = FALSE) +
  labs(x = "Mean log2FC in the most-induced other lineage", y = "Mean log2FC in target lineage", fill = NULL) + theme15
if (requireNamespace("ggrepel", quietly = TRUE))
  pf <- pf + ggrepel::geom_text_repel(aes(label = marker), size = 2.6, max.overlaps = 40)
save_cross_fig(pf, "15A_canonical_marker_status", FIG_SUB, width = 12, height = 4.6)

saveRDS(list(dds = dds, coldata = cd, tpm = tpm, SYM = SYM, CT = CT, GENES = GENES, INTER_V1 = INTER_V1,
             lr_long = lr_long, lr_gene = lr_gene, core_up = core_up, core_down = core_down,
             CANON = CANON, GC_GENES = GC_GENES, HYPOXIA_3D = HYPOXIA_3D, PAR15 = PAR15),
        file.path(OUT, "15A_joint_objects.rds"))

sink(file.path(OUT, "15A_SUMMARY.txt"))
cat("15A summary\n---\n")
cat(sprintf("Genes in joint model: %d; samples: %d; shrinkage: %s\n\n", length(GENES), ncol(dds), DO_SHRINK))
cat("QC joint vs single model (Pearson r of own-induction LFC):\n"); print(qc_joint)
cat("\nControl-series batch (genes |LFC|>1 & padj<0.05 between control series):\n"); print(ctl_qc)
cat("\nLR counts by time:\n"); print(as.data.frame(lr_count))
cat("\nRobust LR summary:\n"); print(as.data.frame(lr_robust_sum))
cat("\nVariance partition:\n"); print(vp_df)
cat("\nGene categories:\n"); print(as.data.frame(cat_sum))
cat("\nCanonical markers:\n"); print(as.data.frame(mk[, c("marker", "target", "n_tp_up_target", "n_tp_LR_did_target",
                                                            "n_tp_up_other", "mean_lfc_target", "mean_lfc_other_max", "verdict")]))
cat("\nTop 25 robust LR genes per lineage:\n")
print(as.data.frame(lr_hit %>% filter(robust) %>% group_by(lineage) %>% slice_head(n = 25) %>%
        select(lineage, symbol, dir_LR, n_tp_LR_did, n_tp_LR_strict, mean_did_min, TPM_induced_target,
               in_shared_core, GC_responsive, hypoxia_3D)))
sink()
log_step(STEP, "Joint contrast analysis completed")
