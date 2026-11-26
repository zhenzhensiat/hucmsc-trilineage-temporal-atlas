# External validation in GSE80614 (BM-MSC), GSE52778 (airway dex), and GSE37521 (ASC).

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

STEP    <- "15D"
FIG_SUB <- "15D_ExternalValidation"
OUT     <- file.path(CROSS_DATA, "15D")
EXT     <- file.path(BASE_DIR, "ExternalValidation15")
for (d in c(OUT, file.path(EXT, c("GSE80614", "GSE37521", "DEX_TABLE"))))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
set.seed(20261115)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
SYM <- J$SYM; CT <- J$CT; GENES <- J$GENES
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
key <- function(type, tp, A, B = "NA") paste(type, tp, A, B, sep = "|")
TPS <- c("4d", "7d", "14d", "21d")

pan <- read.csv(file.path(CROSS_DATA, "15C", "15C_panel_for_external.csv"), stringsAsFactors = FALSE)
SETS <- list()
if (length(J$core_up))   SETS[["Shared core: All Up"]]   <- data.frame(ensembl_id = J$core_up,   symbol = sym_of(J$core_up),   sgn = 1)
if (length(J$core_down)) SETS[["Shared core: All Down"]] <- data.frame(ensembl_id = J$core_down, symbol = sym_of(J$core_down), sgn = 1)
for (pn in unique(pan$panel)) for (m in unique(pan$module[pan$panel == pn])) {
  x <- pan[pan$panel == pn & pan$module == m, ]
  SETS[[paste(pn, m, sep = ": ")]] <- data.frame(ensembl_id = x$ensembl_id, symbol = x$symbol, sgn = x$sgn)
}
log_step(STEP, sprintf("Gene sets: %s", paste(sprintf("%s(%d)", names(SETS), sapply(SETS, nrow)), collapse = "; ")))

did_AO <- sapply(TPS, function(tp) CT[[key("did", tp, "Adi", "Ost")]]$log2FC)
did_AO_p <- sapply(TPS, function(tp) CT[[key("did", tp, "Adi", "Ost")]]$padj)
rownames(did_AO) <- rownames(did_AO_p) <- sym_of(GENES)

rec <- tryCatch(read.csv(file.path(CROSS_DATA, "15B", "15B_recommended_refs_by_scope.csv"), stringsAsFactors = FALSE),
                error = function(e) NULL)
REF_SYMS <- if (!is.null(rec)) unique(na.omit(unlist(rec[, c("ref1", "ref2")]))) else character(0)
REF_SYMS <- unique(c(REF_SYMS, "GAPDH", "ACTB", "B2M", "RPLP0", "TBP"))

summary_rows <- list()
add_sum <- function(dataset, analysis, set, n, stat, p = NA, note = "") {
  summary_rows[[length(summary_rows) + 1]] <<- data.frame(dataset = dataset, analysis = analysis, set = set,
                                                          n = n, statistic = stat, p = p, note = note)
}

read_lines_any <- function(f) {
  con <- if (grepl("\\.gz$", f)) gzfile(f, "r") else file(f, "r")
  on.exit(close(con)); readLines(con, warn = FALSE)
}
read_series_matrix <- function(f) {
  lines <- read_lines_any(f)
  sl <- lines[grepl("^!Sample_", lines)]
  parts  <- lapply(sl, function(l) strsplit(l, "\t", fixed = TRUE)[[1]])
  fields <- vapply(parts, function(p) sub("^!", "", p[1]), character(1))
  vals   <- lapply(parts, function(p) gsub('^"|"$', "", p[-1]))
  n <- max(lengths(vals)); keep <- lengths(vals) == n
  ph <- as.data.frame(setNames(vals[keep], make.unique(fields[keep], sep = "_")),
                      stringsAsFactors = FALSE, check.names = FALSE)
  s <- which(grepl('^"?ID_REF', lines))
  X <- NULL
  if (length(s)) {
    e <- which(grepl("^!series_matrix_table_end", lines)); if (!length(e)) e <- length(lines) + 1
    tab <- read.delim(text = paste(lines[s[1]:(e[1] - 1)], collapse = "\n"), row.names = 1,
                      check.names = FALSE, quote = "\"", stringsAsFactors = FALSE)
    X <- as.matrix(tab); storage.mode(X) <- "double"
  }
  list(expr = X, pheno = ph)
}
read_gpl <- function(f) {
  lines <- read_lines_any(f)
  b <- which(grepl("^!platform_table_begin", lines)); e <- which(grepl("^!platform_table_end", lines))
  if (length(b)) lines <- lines[(b[1] + 1):(if (length(e)) e[1] - 1 else length(lines))]
  lines <- lines[!grepl("^[#^!]", lines)]
  tab <- read.delim(text = paste(lines, collapse = "\n"), check.names = FALSE, quote = "", comment.char = "",
                    stringsAsFactors = FALSE, fill = TRUE)
  idc <- intersect(c("ID", "ID_REF", "Probe_Id", "PROBE_ID"), colnames(tab))[1]
  sc  <- intersect(c("Gene symbol", "Gene Symbol", "Symbol", "SYMBOL", "ILMN_Gene", "GENE_SYMBOL",
                     "gene_symbol", "IDENTIFIER"), colnames(tab))[1]
  if (is.na(sc) && "gene_assignment" %in% colnames(tab)) {
    sym <- vapply(strsplit(as.character(tab$gene_assignment), " // ", fixed = TRUE),
                  function(x) if (length(x) >= 2) trimws(x[2]) else NA_character_, character(1))
  } else if (!is.na(sc)) sym <- as.character(tab[[sc]]) else stop("No symbol column found in ", basename(f))
  sym <- trimws(sub(" ?///.*$", "", sym))
  out <- data.frame(ID = as.character(tab[[idc]]), SYMBOL = sym, stringsAsFactors = FALSE)
  out[!is.na(out$SYMBOL) & out$SYMBOL != "" & out$SYMBOL != "---", ]
}
probe_map_for <- function(dir, probe_ids, gpl_hint) {
  f <- list.files(dir, pattern = paste0("^", gpl_hint, ".*(annot|txt|soft|tsv)"), full.names = TRUE, ignore.case = TRUE)
  if (length(f)) { log_step(STEP, paste("  annotation:", basename(f[1]))); return(read_gpl(f[1])) }
  if (all(grepl("^ILMN_", head(probe_ids, 100))) && requireNamespace("illuminaHumanv3.db", quietly = TRUE)) {
    log_step(STEP, "  annotation: illuminaHumanv3.db")
    s <- AnnotationDbi::mapIds(illuminaHumanv3.db::illuminaHumanv3.db, keys = probe_ids, column = "SYMBOL",
                               keytype = "PROBEID", multiVals = "first")
    return(data.frame(ID = probe_ids, SYMBOL = unname(s), stringsAsFactors = FALSE) %>% filter(!is.na(SYMBOL)))
  }
  stop(sprintf("No %s annotation in %s (download GPL annot/full table, or install illuminaHumanv3.db)", gpl_hint, dir))
}
collapse_to_gene <- function(X, map) {
  m <- map$SYMBOL[match(rownames(X), map$ID)]
  keep <- !is.na(m); X <- X[keep, , drop = FALSE]; m <- m[keep]
  o <- order(m, -rowMeans(X, na.rm = TRUE)); X <- X[o, , drop = FALSE]; m <- m[o]
  d <- !duplicated(m); X <- X[d, , drop = FALSE]; rownames(X) <- m[d]
  X
}
prep_array <- function(X) {
  X <- X[rowSums(is.na(X)) == 0, , drop = FALSE]
  if (max(X, na.rm = TRUE) > 100) X <- log2(pmax(X, 0) + 1)
  if (requireNamespace("limma", quietly = TRUE)) X <- limma::normalizeBetweenArrays(X, method = "quantile")
  X
}

ext_scores <- function(D, set) {
  if (max(abs(D), na.rm = TRUE) > 30) warning("ext_scores: |D| > 30, data probably not log2-scaled")
  s <- set[set$symbol %in% rownames(D), ]
  if (!nrow(s)) return(list(score = rep(NA_real_, ncol(D)), n = 0))
  list(score = colMeans(D[s$symbol, , drop = FALSE] * s$sgn), n = nrow(s))
}

null_z <- function(D, X, set, cols, n_perm = 1000) {
  s <- set[set$symbol %in% rownames(D), ]
  if (nrow(s) < 2) return(c(z = NA, p = NA, obs = NA))
  obs <- mean(colMeans(D[s$symbol, cols, drop = FALSE] * s$sgn))
  bins <- cut(rank(rowMeans(X)), 10, labels = FALSE); names(bins) <- rownames(X)
  bl <- split(names(bins), bins)
  sb <- bins[s$symbol]
  pk <- matrix(NA_character_, nrow = length(sb), ncol = n_perm)
  for (b in unique(sb)) {
    w <- which(sb == b)
    pk[w, ] <- sample(bl[[as.character(b)]], length(w) * n_perm, replace = TRUE)
  }
  nul <- apply(pk, 2, function(g) mean(colMeans(D[g, cols, drop = FALSE] * s$sgn)))
  c(z = (obs - mean(nul)) / sd(nul), p = (1 + sum(abs(nul - mean(nul)) >= abs(obs - mean(nul)))) / (n_perm + 1), obs = obs)
}
set_tests <- function(lfc, padj, set_ids, label, dataset) {
  ok <- !is.na(lfc); lfc <- lfc[ok]; padj <- padj[ok]; padj[is.na(padj)] <- 1
  inset <- names(lfc) %in% set_ids
  if (sum(inset) < 2) return(NULL)
  up <- padj < 0.05 & lfc > 0; dn <- padj < 0.05 & lfc < 0
  fu <- fisher.test(table(factor(inset, c(TRUE, FALSE)), factor(up, c(TRUE, FALSE))))
  fd <- fisher.test(table(factor(inset, c(TRUE, FALSE)), factor(dn, c(TRUE, FALSE))))
  w  <- wilcox.test(lfc[inset], lfc[!inset])
  data.frame(dataset = dataset, set = label, n_found = sum(inset), mean_lfc = mean(lfc[inset]),
             frac_up = mean(up[inset]), frac_down = mean(dn[inset]),
             OR_up = unname(fu$estimate), p_up = fu$p.value, OR_down = unname(fd$estimate), p_down = fd$p.value,
             wilcox_p = w$p.value)
}

D1 <- tryCatch({
  if (!requireNamespace("airway", quietly = TRUE)) stop("package 'airway' not installed (BiocManager::install('airway'))")
  suppressPackageStartupMessages({ library(DESeq2); library(SummarizedExperiment) })
  log_step(STEP, "D1 airway: DESeq2 ~ cell + dex")
  e <- new.env(); data("airway", package = "airway", envir = e); se <- e$airway
  se$dex <- relevel(factor(se$dex), ref = "untrt"); se$cell <- factor(se$cell)
  dds_a <- DESeqDataSet(se, design = ~ cell + dex)
  dds_a <- dds_a[rowSums(counts(dds_a) >= 10) >= 4, ]
  dds_a <- DESeq(dds_a, quiet = TRUE)
  ra <- results(dds_a, name = "dex_trt_vs_untrt")
  lfc <- setNames(ra$log2FoldChange, rownames(ra)); padj <- setNames(ra$padj, rownames(ra))
  tt <- bind_rows(lapply(names(SETS), function(sn) set_tests(lfc, padj, SETS[[sn]]$ensembl_id, sn, "airway (ASM, dex 1uM 18h)")))
  write.csv(tt, file.path(OUT, "15D1_airway_set_tests.csv"), row.names = FALSE)
  for (i in seq_len(nrow(tt))) add_sum("airway", "set test (dex vs untreated)", tt$set[i], tt$n_found[i],
                                       tt$mean_lfc[i], min(tt$p_up[i], tt$p_down[i]),
                                       sprintf("frac up %.2f / down %.2f", tt$frac_up[i], tt$frac_down[i]))

  f12g <- list.files(CROSS_DATA, pattern = "^12G_shared_402_direction\\.csv$", recursive = TRUE, full.names = TRUE)
  if (length(f12g)) {
    core <- read.csv(f12g[1], stringsAsFactors = FALSE)
    core$ours <- rowMeans(core[, c("meanLFC_Adi", "meanLFC_Ost", "meanLFC_Cho")])
    core$airway <- lfc[core$ensembl_id]
    ok <- is.finite(core$airway)
    ct <- cor.test(core$ours[ok], core$airway[ok], method = "spearman", exact = FALSE)
    add_sum("airway", "Spearman: shared-core mean LFC vs airway dex LFC", "402 shared genes", sum(ok), unname(ct$estimate), ct$p.value)
    p <- ggplot(core[ok, ], aes(ours, airway, colour = category)) + geom_point(size = 1) +
      geom_hline(yintercept = 0, linewidth = 0.3) + geom_vline(xintercept = 0, linewidth = 0.3) +
      scale_colour_manual(values = c("All Up" = "#B2182B", "All Down" = "#2166AC", "Mixed" = "grey60")) +
      labs(x = "Mean log2FC across three induction media (this study)", y = "log2FC dex vs untreated (airway)",
           title = sprintf("Shared core vs dexamethasone in airway smooth muscle (rho = %.2f)", ct$estimate), colour = NULL) + theme15
    save_cross_fig(p, "15D1_airway_shared_core_scatter", FIG_SUB, width = 6.5, height = 5)
  }
  tt
}, error = function(e) { log_step(STEP, paste("D1 skipped:", e$message)); NULL })

D2 <- tryCatch(withCallingHandlers({
  dirs <- c(file.path(EXT, "GSE80614"), file.path(BASE_DIR, "ExternalValidation", "data", "GSE80614"))
  fm <- unlist(lapply(dirs, function(d) list.files(d, pattern = "series_matrix", full.names = TRUE)))
  if (!length(fm)) stop("GSE80614 series matrix not found")
  log_step(STEP, paste("D2 GSE80614:", fm[1]))
  sm <- read_series_matrix(fm[1])
  if (is.null(sm$expr)) stop("series matrix has no expression table")
  ph <- sm$pheno
  ph$title <- ph$Sample_title
  ph$lineage <- ifelse(grepl("^AD|adipo", ph$title, ignore.case = TRUE), "Adi",
                ifelse(grepl("^OS|osteo", ph$title, ignore.case = TRUE), "Ost", NA))
  tstr <- sub("^(AD|OS)_(.+)-[0-9]+$", "\\2", ph$title)
  hrs <- ifelse(grepl("hr$", tstr), suppressWarnings(as.numeric(sub("hr$", "", tstr))),
         ifelse(grepl("d$", tstr), suppressWarnings(as.numeric(sub("d$", "", tstr))) * 24, NA))
  hrs[tstr == "05hr"] <- 0.5
  ph$time_h <- hrs
  ph$rep <- sub(".*-([0-9]+)$", "\\1", ph$title)
  write.csv(ph[, c("Sample_geo_accession", "title", "lineage", "time_h", "rep",
                   grep("characteristics", colnames(ph), value = TRUE))],
            file.path(OUT, "15D2_GSE80614_pheno_parsed.csv"), row.names = FALSE)
  ph <- ph[!is.na(ph$lineage) & !is.na(ph$time_h), ]
  X <- sm$expr[, ph$Sample_geo_accession, drop = FALSE]
  map <- NULL
  for (dd in unique(c(dirname(fm[1]), file.path(EXT, "GSE80614")))) {
    map <- tryCatch(probe_map_for(dd, rownames(X), "GPL6947"), error = function(e) NULL)
    if (!is.null(map)) break
  }
  if (is.null(map)) stop("GPL6947 annotation not found: put GPL6947.annot.gz (or full table txt) in ExternalValidation15/GSE80614/, or install illuminaHumanv3.db")
  X <- collapse_to_gene(prep_array(X), map)
  log_step(STEP, sprintf("  GSE80614: %d genes x %d samples", nrow(X), ncol(X)))
  ph$stage <- ifelse(ph$time_h == 0, "0h", ifelse(ph$time_h >= 72, "late", "mid"))

  base <- sapply(seq_len(nrow(ph)), function(i) {
    b <- which(ph$stage == "0h" & ph$rep == ph$rep[i]); if (!length(b)) b <- which(ph$stage == "0h")
    rowMeans(X[, b, drop = FALSE])
  })
  D <- X - base
  late <- ph$stage == "late"

  suppressPackageStartupMessages(library(limma))
  use <- ph$stage %in% c("0h", "late")
  grp <- ifelse(ph$stage[use] == "0h", "Base", paste0(ph$lineage[use], "_late"))
  if (length(unique(ph$lineage[ph$stage == "0h"])) == 2) grp <- paste0(ph$lineage[use], "_", ph$stage[use])
  g <- factor(make.names(grp)); r <- factor(ph$rep[use])
  design <- if (nlevels(r) > 1 && all(table(g, r) > 0)) model.matrix(~ 0 + g + r) else model.matrix(~ 0 + g)
  colnames(design) <- sub("^g", "", colnames(design))
  b_adi <- if ("Adi_0h" %in% colnames(design)) "Adi_0h" else "Base"
  b_ost <- if ("Ost_0h" %in% colnames(design)) "Ost_0h" else "Base"
  cons <- c(Adi_vs_0h = sprintf("Adi_late - %s", b_adi), Ost_vs_0h = sprintf("Ost_late - %s", b_ost),
            DiD_Adi_vs_Ost = sprintf("(Adi_late - %s) - (Ost_late - %s)", b_adi, b_ost),
            Direct_Adi_vs_Ost = "Adi_late - Ost_late")
  cm <- makeContrasts(contrasts = unname(cons), levels = design); colnames(cm) <- names(cons)
  fit <- eBayes(contrasts.fit(lmFit(X[, use], design), cm))
  tabs <- lapply(names(cons), function(k) topTable(fit, coef = k, number = Inf, sort.by = "none"))
  names(tabs) <- names(cons)
  ext <- data.frame(symbol = rownames(X), sapply(tabs, function(t) t$logFC), check.names = FALSE)
  extp <- sapply(tabs, function(t) t$adj.P.Val); colnames(extp) <- paste0(names(cons), "_padj")
  ext <- cbind(ext, extp)
  write.csv(ext, gzfile(file.path(OUT, "15D2_GSE80614_limma.csv.gz")), row.names = FALSE)

  conc <- bind_rows(lapply(TPS, function(tp) {
    sig <- did_AO_p[, tp] < 0.05 & abs(did_AO[, tp]) > 1
    gs  <- intersect(rownames(did_AO)[sig], ext$symbol)
    o   <- did_AO[gs, tp]; x <- ext$DiD_Adi_vs_Ost[match(gs, ext$symbol)]
    agree <- sum(sign(o) == sign(x)); n <- length(gs)
    bt <- if (n > 0) binom.test(agree, n, 0.5)$p.value else NA
    rho <- if (n > 2) suppressWarnings(cor(o, x, method = "spearman")) else NA
    data.frame(our_time = tp, n_genes = n, sign_agreement = agree / max(n, 1), binom_p = bt, spearman = rho)
  }))
  write.csv(conc, file.path(OUT, "15D2_GSE80614_DiD_concordance.csv"), row.names = FALSE)
  for (i in seq_len(nrow(conc))) add_sum("GSE80614", sprintf("Adi-vs-Ost DiD sign agreement (our %s genes)", conc$our_time[i]),
                                         "DiD-significant genes", conc$n_genes[i], conc$sign_agreement[i], conc$binom_p[i],
                                         sprintf("spearman %.2f", conc$spearman[i]))

  sc_rows <- list()
  for (sn in names(SETS)) {
    es <- ext_scores(D, SETS[[sn]])
    sc_rows[[sn]] <- data.frame(set = sn, n_found = es$n, sample = ph$Sample_geo_accession, lineage = ph$lineage,
                                time_h = ph$time_h, stage = ph$stage, score = es$score)
  }
  sc <- bind_rows(sc_rows)
  write.csv(sc, file.path(OUT, "15D2_GSE80614_module_scores.csv"), row.names = FALSE)
  auc <- function(pos, neg) { pos <- pos[!is.na(pos)]; neg <- neg[!is.na(neg)]
    if (!length(pos) || !length(neg)) return(NA); r <- rank(c(pos, neg))
    (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
  diff_auc <- bind_rows(lapply(c("ScoreCard", "Canonical", "LR_top30"), function(pn) {
    a <- sc %>% filter(set == paste0(pn, ": Adi"), stage == "late"); o <- sc %>% filter(set == paste0(pn, ": Ost"), stage == "late")
    if (!nrow(a) || !nrow(o)) return(NULL)
    dd <- a$score - o$score[match(a$sample, o$sample)]
    data.frame(panel = pn, n_Adi_genes = a$n_found[1], n_Ost_genes = o$n_found[1],
               AUC_AdiModule = auc(a$score[a$lineage == "Adi"], a$score[a$lineage == "Ost"]),
               AUC_OstModule = auc(o$score[o$lineage == "Ost"], o$score[o$lineage == "Adi"]),
               AUC_difference = auc(dd[a$lineage == "Adi"], dd[a$lineage == "Ost"]),
               mean_diff_Adi = mean(dd[a$lineage == "Adi"]), mean_diff_Ost = mean(dd[a$lineage == "Ost"]))
  }))
  write.csv(diff_auc, file.path(OUT, "15D2_GSE80614_identity_AUC.csv"), row.names = FALSE)
  for (i in seq_len(nrow(diff_auc))) add_sum("GSE80614", "AUC (Adi-Ost module difference), late samples", diff_auc$panel[i],
                                             diff_auc$n_Adi_genes[i] + diff_auc$n_Ost_genes[i], diff_auc$AUC_difference[i])

  for (sn in c("ScoreCard: Exposure", "Shared core: All Up", "Shared core: All Down")) {
    if (is.null(SETS[[sn]])) next
    for (L in c("Adi", "Ost")) {
      nz <- null_z(D, X, SETS[[sn]], which(late & ph$lineage == L))
      add_sum("GSE80614", sprintf("late %s vs 0h, matched-random-set z", L), sn, sum(SETS[[sn]]$symbol %in% rownames(X)),
              unname(nz["z"]), unname(nz["p"]), sprintf("mean score %.2f", nz["obs"]))
    }
  }

  sds <- apply(X, 1, stats::sd); pr <- rank(sds) / length(sds)
  rs <- data.frame(gene = REF_SYMS, in_data = REF_SYMS %in% names(sds),
                   SD = sds[REF_SYMS], SD_percentile = pr[REF_SYMS])
  write.csv(rs, file.path(OUT, "15D2_GSE80614_reference_stability.csv"), row.names = FALSE)

  pdat <- sc %>% filter(stage == "late", set %in% c("ScoreCard: Adi", "ScoreCard: Ost", "Canonical: Adi", "Canonical: Ost"))
  if (nrow(pdat)) {
    p <- ggplot(pdat, aes(lineage, score, fill = lineage)) + geom_boxplot(width = 0.6, outlier.size = 0.6) +
      geom_jitter(width = 0.1, size = 0.8) + geom_hline(yintercept = 0, linewidth = 0.3) + facet_wrap(~ set, nrow = 1) +
      scale_fill_manual(values = c(Adi = "#E64B35", Ost = "#4DBBD5")) +
      labs(x = "GSE80614 late cultures (72–96 h)", y = "Module score (log2 vs 0 h)", fill = NULL) + theme15
    save_cross_fig(p, "15D2_GSE80614_identity_modules", FIG_SUB, width = 10, height = 4)
  }
  list(conc = conc, auc = diff_auc)
}, error = function(e) {
  cat("D2 ERROR CALL:
", file = file.path(OUT, "15D2_traceback.txt"))
  cat(paste(deparse(conditionCall(e)), collapse = "
"), "
", file = file.path(OUT, "15D2_traceback.txt"), append = TRUE)
  cat("STACK:
", file = file.path(OUT, "15D2_traceback.txt"), append = TRUE)
  capture.output(print(sys.calls()), file = file.path(OUT, "15D2_traceback.txt"), append = TRUE)
}), error = function(e) { log_step(STEP, paste("D2 skipped:", e$message)); NULL })

D3 <- tryCatch({
  dd3 <- file.path(EXT, "GSE37521")
  fm <- list.files(dd3, pattern = "series_matrix", full.names = TRUE)
  if (!length(fm)) stop("GSE37521 series matrix not found")
  log_step(STEP, paste("D3 GSE37521:", basename(fm[1])))
  sm <- read_series_matrix(fm[1])
  gene_level <- FALSE
  if (is.null(sm$expr) || nrow(sm$expr) == 0) {
    rpm <- list.files(dd3, pattern = "RPM.*[.]txt[.]gz$", full.names = TRUE)
    if (!length(rpm)) stop("series matrix has no expression table and no RPM file")
    log_step(STEP, paste("D3 GSE37521: series matrix has no table, using", basename(rpm[1])))
    hl <- readLines(gzfile(rpm[1]), n = 10)
    fld <- function(i) { v <- strsplit(hl[i], "	", fixed = TRUE)[[1]]; length(v) <- 106; v[11:106] }
    bc <- fld(4); src <- fld(6); dst <- fld(7); dayv <- fld(8); pat <- fld(9)
    ok <- !is.na(bc) & nzchar(bc)
    bc <- bc[ok]; src <- src[ok]; dst <- dst[ok]; dayv <- dayv[ok]; pat <- pat[ok]
    dat <- read.delim(gzfile(rpm[1]), skip = 11, header = FALSE, fill = TRUE,
                      stringsAsFactors = FALSE, check.names = FALSE)
    X <- as.matrix(dat[, 11:(10 + length(bc))]); storage.mode(X) <- "double"
    rownames(X) <- dat[[1]]; colnames(X) <- bc
    X <- X[!grepl("^RNA_SPIKE|^ERCC|^SingleRead", rownames(X)), , drop = FALSE]
    ph <- data.frame(
      Sample_geo_accession = bc, Sample_title = bc, Sample_platform_id = "GPL10999",
      cell_type = ifelse(grepl("^FB", src), "FB", "MSC"),
      lineage = unname(c(NI = "None", A = "Adi", O = "Ost", C = "Cho")[dst]),
      day = suppressWarnings(as.numeric(sub("^d", "", dayv))),
      donor = pat, stringsAsFactors = FALSE)
    sm <- list(expr = X, pheno = ph)
    gene_level <- TRUE
  }
  ph <- sm$pheno
  gpl <- unique(ph$Sample_platform_id)[1]
  map_file <- file.path(dd3, "GSE37521_sample_map.csv")
  if (isTRUE(gene_level)) {
    smap <- data.frame(GSM = ph$Sample_geo_accession, title = ph$Sample_title,
                       cell_type = ph$cell_type, lineage = ph$lineage,
                       day = ph$day, donor = ph$donor, stringsAsFactors = FALSE)
    write.csv(smap, file.path(dd3, "GSE37521_sample_map.csv"), row.names = FALSE)
  } else if (file.exists(map_file)) {
    smap <- read.csv(map_file, stringsAsFactors = FALSE)
  } else {
    txt <- tolower(apply(ph[, grep("title|source|characteristics|description", colnames(ph)), drop = FALSE], 1, paste, collapse = " | "))
    day <- suppressWarnings(as.numeric(ifelse(grepl("day ?[0-9]+", txt), sub(".*day ?([0-9]+).*", "\\1", txt),
                            ifelse(grepl("\\bd ?[0-9]+\\b", txt, perl = TRUE),
                                   sub(".*\\bd ?([0-9]+)\\b.*", "\\1", txt, perl = TRUE), NA))))
    smap <- data.frame(
      GSM = ph$Sample_geo_accession, title = ph$Sample_title,
      cell_type = ifelse(grepl("fibro", txt), "FB", ifelse(grepl("adipose|asc|msc|stem|stromal", txt), "MSC", NA)),
      lineage = ifelse(grepl("adipo", txt), "Adi", ifelse(grepl("osteo", txt), "Ost", ifelse(grepl("chondro", txt), "Cho",
                ifelse(grepl("control|undiff|growth|expansion", txt) | day %in% 0, "None", NA)))),
      day = day,
      donor = ifelse(grepl("donor ?[0-9a-z]+", txt), sub(".*donor ?([0-9a-z]+).*", "\\1", txt), "1"),
      stringsAsFactors = FALSE)
    write.csv(cbind(smap, ph[, grep("characteristics|source", colnames(ph)), drop = FALSE]),
              file.path(dd3, "GSE37521_sample_map_AUTO.csv"), row.names = FALSE)
    file.copy(file.path(dd3, "GSE37521_sample_map_AUTO.csv"), file.path(OUT, "15D3_GSE37521_sample_map_AUTO.csv"), overwrite = TRUE)
    if (any(is.na(smap$cell_type) | is.na(smap$lineage) | is.na(smap$day)))
      stop("Incomplete metadata parsing: complete ExternalValidation15/GSE37521/GSE37521_sample_map_AUTO.csv and save as GSE37521_sample_map.csv")
  }
  smap <- smap[match(ph$Sample_geo_accession, smap$GSM), ]
  smap <- smap[!is.na(smap$GSM) & !is.na(smap$day) & !is.na(smap$cell_type), ]
  X <- sm$expr[, smap$GSM, drop = FALSE]
  if (!isTRUE(gene_level)) {
    map <- probe_map_for(dd3, rownames(X), gpl)
    X <- collapse_to_gene(prep_array(X), map)
  } else {

    X <- X[rowSums(is.na(X)) == 0, , drop = FALSE]
    X <- X[!duplicated(rownames(X)), , drop = FALSE]
    X <- X[rowMeans(X) >= 1, , drop = FALSE]
    X <- log2(pmax(X, 0) + 1)
    if (requireNamespace("limma", quietly = TRUE)) X <- limma::normalizeBetweenArrays(X, method = "quantile")
  }
  log_step(STEP, sprintf("  D3 expression range after transform: %.2f to %.2f", min(X), max(X)))
  if (max(X) > 30) stop("D3 data are not on log2 scale (max > 30) - check input")
  log_step(STEP, sprintf("  GSE37521: %d genes x %d samples (%s)", nrow(X), ncol(X), gpl))
  base <- sapply(seq_len(nrow(smap)), function(i) {
    b <- which(smap$day == 0 & smap$cell_type == smap$cell_type[i] & smap$donor == smap$donor[i])
    if (!length(b)) b <- which(smap$day == 0 & smap$cell_type == smap$cell_type[i])
    rowMeans(X[, b, drop = FALSE])
  })
  D <- X - base
  rows <- list()
  for (sn in names(SETS)) {
    es <- ext_scores(D, SETS[[sn]])
    rows[[sn]] <- data.frame(set = sn, n_found = es$n, smap[, c("GSM", "cell_type", "lineage", "day", "donor")], score = es$score)
  }
  sc <- bind_rows(rows)
  write.csv(sc, file.path(OUT, "15D3_GSE37521_module_scores.csv"), row.names = FALSE)

  nat <- list()
  for (sn in intersect(c("ScoreCard: Exposure", "Shared core: All Up", "Shared core: All Down"), names(SETS))) {
    for (ct in unique(smap$cell_type)) for (L in c("Adi", "Ost", "Cho")) {
      cols <- which(smap$cell_type == ct & smap$lineage == L & smap$day >= 3)
      if (!length(cols)) next
      nz <- null_z(D, X, SETS[[sn]], cols)
      nat[[paste(sn, ct, L)]] <- data.frame(set = sn, cell_type = ct, lineage = L, dex_in_medium = L != "Cho",
                                            n_samples = length(cols), mean_score = unname(nz["obs"]),
                                            z = unname(nz["z"]), p = unname(nz["p"]))
      add_sum("GSE37521", sprintf("%s %s day>=3 (dex in medium: %s)", ct, L, L != "Cho"), sn,
              sum(SETS[[sn]]$symbol %in% rownames(X)), unname(nz["z"]), unname(nz["p"]), sprintf("mean score %.2f", nz["obs"]))
    }
  }
  nat_df <- bind_rows(nat)
  write.csv(nat_df, file.path(OUT, "15D3_GSE37521_natural_experiment.csv"), row.names = FALSE)

  idn <- sc %>% filter(grepl("^(ScoreCard|Canonical): (Adi|Ost|Cho)$", set), day >= 3) %>%
    mutate(panel = sub(":.*", "", set), module = sub(".*: ", "", set)) %>%
    filter(module == lineage) %>% group_by(panel, module, cell_type) %>%
    summarise(mean_score = mean(score, na.rm = TRUE), n = n(), .groups = "drop")
  write.csv(idn, file.path(OUT, "15D3_GSE37521_identity_MSC_vs_FB.csv"), row.names = FALSE)
  pd <- sc %>% filter(set %in% c("ScoreCard: Exposure", "Shared core: All Up"), lineage != "None")
  if (nrow(pd)) {
    p <- ggplot(pd, aes(day, score, colour = lineage, group = interaction(lineage, donor))) + geom_line() + geom_point(size = 1) +
      geom_hline(yintercept = 0, linewidth = 0.3) + facet_grid(set ~ cell_type) +
      scale_colour_manual(values = c(Adi = "#E64B35", Ost = "#4DBBD5", Cho = "#00A087")) +
      labs(x = "Day of induction (GSE37521)", y = "Score (log2 vs day 0)", colour = NULL,
           caption = "chondrogenic medium in GSE37521 contains no dexamethasone") + theme15
    save_cross_fig(p, "15D3_GSE37521_exposure_natural_experiment", FIG_SUB, width = 9, height = 6)
  }
  nat_df
}, error = function(e) { log_step(STEP, paste("D3 skipped:", e$message)); NULL })

D4 <- tryCatch({
  fs <- list.files(file.path(EXT, "DEX_TABLE"), pattern = "\\.(csv|tsv|txt)$", full.names = TRUE)
  if (!length(fs)) stop("no table in ExternalValidation15/DEX_TABLE/")
  bind_rows(lapply(fs, function(f) {
    tb <- if (grepl("\\.csv$", f)) read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) else read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    pick <- function(cands) intersect(cands, colnames(tb))[1]
    cs <- pick(c("symbol", "gene", "Gene", "gene_name", "SYMBOL", "gene_symbol", "Gene.name", "external_gene_name"))
    cl <- pick(c("log2FoldChange", "logFC", "log2FC", "LFC", "log2_fold_change"))
    cp <- pick(c("padj", "adj.P.Val", "FDR", "qvalue", "q_value", "p_adj"))
    if (is.na(cs) || is.na(cl)) stop("cannot find symbol/log2FC columns in ", basename(f))
    tb <- tb[!duplicated(tb[[cs]]), ]
    lfc <- setNames(as.numeric(tb[[cl]]), tb[[cs]])
    padj <- if (!is.na(cp)) setNames(as.numeric(tb[[cp]]), tb[[cs]]) else setNames(rep(0.01, nrow(tb)), tb[[cs]])
    tt <- bind_rows(lapply(names(SETS), function(sn) set_tests(lfc, padj, SETS[[sn]]$symbol, sn, basename(f))))
    for (i in seq_len(nrow(tt))) add_sum(basename(f), "set test (dex vs no dex)", tt$set[i], tt$n_found[i], tt$mean_lfc[i],
                                         min(tt$p_up[i], tt$p_down[i]), sprintf("frac up %.2f / down %.2f", tt$frac_up[i], tt$frac_down[i]))
    tt
  }))
}, error = function(e) { log_step(STEP, paste("D4 skipped:", e$message)); NULL })
if (!is.null(D4)) write.csv(D4, file.path(OUT, "15D4_dex_table_set_tests.csv"), row.names = FALSE)

summ <- bind_rows(summary_rows)
write.csv(summ, file.path(OUT, "15D_external_summary.csv"), row.names = FALSE)
sink(file.path(OUT, "15D_SUMMARY.txt"))
cat("15D external validation summary\n---\n")
cat(sprintf("D1 airway: %s\nD2 GSE80614: %s\nD3 GSE37521: %s\nD4 dex tables: %s\n\n",
            ifelse(is.null(D1), "skipped", "done"), ifelse(is.null(D2), "skipped", "done"),
            ifelse(is.null(D3), "skipped", "done"), ifelse(is.null(D4), "skipped", "done")))
print(summ)
sink()
log_step(STEP, "External validation completed")
