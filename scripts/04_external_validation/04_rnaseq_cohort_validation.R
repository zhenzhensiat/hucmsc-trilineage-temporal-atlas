# Evaluate composite modules and induction controls across external RNA-seq datasets.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(limma); library(edgeR) })
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15G"; FIG_SUB <- "15G_ExternalRNAseq"
OUT <- file.path(CROSS_DATA, "15G"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
EXT <- file.path(BASE_DIR, "ExternalValidation15")
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

DATASETS <- list(
  list(id = "GSE204847", design = "multi_lineage", tissue = "adipose-derived progenitors (3-day trilineage)"),
  list(id = "GSE198275", design = "multi_lineage", tissue = "adipose-derived progenitors (trilineage)"),
  list(id = "GSE109503", design = "time_course", lineage = "Cho", tissue = "bone marrow MSC chondrogenesis, 3 donors"),
  list(id = "GSE198481", design = "time_course", lineage = "Adi", tissue = "adipose-derived progenitors adipogenesis, 2 donors"),
  list(id = "GSE37521_ML", design = "multi_lineage", tissue = "adipose-derived MSCs (Jaager 2012), trilineage d3-7 pooled, 2 donors"))
MATCH_LOG <- list()
TOPN <- 50
LINS <- c("Adi", "Ost", "Cho")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds")); SYM <- J$SYM
lr <- read.csv(file.path(CROSS_DATA, "15A", "15A_lineage_resolving_genes.csv"), stringsAsFactors = FALSE)
pan <- read.csv(file.path(CROSS_DATA, "15C", "15C_panel_for_external.csv"), stringsAsFactors = FALSE)
SETS <- list()
for (L in LINS) for (d in c("Up", "Down")) {
  x <- lr %>% filter(lineage == L, robust, dir_LR == d) %>% arrange(desc(mean_did_min))
  SETS[[paste0(L, " biomarkers ", d, " (top ", TOPN, ")")]] <- data.frame(symbol = head(x$symbol, TOPN), sgn = ifelse(d == "Up", 1, -1))
}
for (pn in c("ScoreCard", "Canonical")) for (m in unique(pan$module[pan$panel == pn])) {
  x <- pan[pan$panel == pn & pan$module == m, ]
  SETS[[paste0(pn, ": ", m)]] <- data.frame(symbol = x$symbol, sgn = x$sgn)
}

auc <- function(pos, neg) { pos <- pos[!is.na(pos)]; neg <- neg[!is.na(neg)]
  if (!length(pos) || !length(neg)) return(NA_real_); r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }

read_expr <- function(dir) {
  fs <- list.files(dir, pattern = "\\.(csv|tsv|txt)(\\.gz)?$", full.names = TRUE)
  fs <- fs[!grepl("sample_sheet", basename(fs))]
  if (!length(fs)) stop("no expression file in ", dir)

  clean <- grep("_expression\\.csv$", basename(fs), value = FALSE)
  f <- if (length(clean)) fs[clean[1]] else fs[1]
  tb <- if (grepl("\\.csv(\\.gz)?$", f)) read.csv(f, check.names = FALSE, stringsAsFactors = FALSE) else
    read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
  symcol <- intersect(c("gene_name", "symbol", "Symbol", "gene_symbol", "GeneSymbol", "external_gene_name"), colnames(tb))[1]
  ids <- as.character(tb[[1]])
  num <- vapply(tb, is.numeric, logical(1)); num[1] <- FALSE
  X <- as.matrix(tb[, num, drop = FALSE])
  ens <- sub("\\..*$", "", ids)
  sym <- if (!is.na(symcol)) as.character(tb[[symcol]]) else ifelse(grepl("^ENSG", ens), unname(SYM[ens]), ids)
  keep <- !is.na(sym) & sym != ""
  X <- X[keep, , drop = FALSE]; sym <- sym[keep]
  list(X = X, sym = sym, file = basename(f))
}

run_one <- function(ds) {
  dir <- file.path(EXT, ds$id)
  ss_f <- file.path(dir, "sample_sheet.csv")
  if (!file.exists(ss_f)) stop("sample_sheet.csv missing in ", dir)
  ss <- read.csv(ss_f, stringsAsFactors = FALSE)
  E <- read_expr(dir)
  ss <- ss[ss$sample %in% colnames(E$X), ]
  if (nrow(ss) < 4) stop("fewer than 4 samples matched between sample_sheet and matrix")
  X <- E$X[, ss$sample, drop = FALSE]
  is_count <- all(abs(X - round(X)) < 1e-6, na.rm = TRUE) && max(X, na.rm = TRUE) > 1000

  if (is_count) X <- rowsum(X, E$sym) else {
    o <- order(E$sym, -rowMeans(X)); X <- X[o, , drop = FALSE]; s <- E$sym[o]; X <- X[!duplicated(s), , drop = FALSE]; rownames(X) <- s[!duplicated(s)]
  }
  ss$donor <- if ("donor" %in% colnames(ss)) as.character(ss$donor) else "1"
  ss$grp <- make.names(ifelse(ss$lineage == "None", paste0("Base_d", ss$day), paste0(ss$lineage, "_d", ss$day)))
  g <- factor(ss$grp); don <- factor(ss$donor)
  design <- if (nlevels(don) > 1) model.matrix(~ 0 + g + don) else model.matrix(~ 0 + g)
  colnames(design) <- sub("^g", "", colnames(design))
  if (is_count) {
    y <- DGEList(X); keep <- filterByExpr(y, group = g); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
    v <- voom(y, design); fit <- lmFit(v, design); LX <- v$E; trend <- FALSE
  } else {
    LX <- log2(pmax(X, 0) + 1); LX <- LX[rowMeans(LX) > 1, , drop = FALSE]
    fit <- lmFit(LX, design); trend <- TRUE
  }
  log_step(STEP, sprintf("  %s: %d genes x %d samples (%s; %s)", ds$id, nrow(LX), ncol(LX), E$file, ifelse(is_count, "counts/voom", "log2 expr")))
  MATCH_LOG[[ds$id]] <<- bind_rows(lapply(names(SETS), function(sn) {
    sy <- SETS[[sn]]$symbol
    data.frame(dataset = ds$id, set = sn, n_set = length(sy),
               n_in_matrix = sum(sy %in% rownames(X)), n_after_filter = sum(sy %in% rownames(LX)),
               missing_from_matrix = paste(setdiff(sy, rownames(X)), collapse = ";"),
               removed_by_expression_filter = paste(setdiff(intersect(sy, rownames(X)), rownames(LX)), collapse = ";"),
               stringsAsFactors = FALSE)
  }))
  res <- list(); scores <- list()
  if (ds$design == "multi_lineage") {
    for (d in sort(unique(ss$day[ss$lineage != "None"]))) {
      Ls <- intersect(LINS, unique(ss$lineage[ss$day == d & ss$lineage != "None"]))
      if (length(Ls) < 2) next
      for (L in Ls) {
        oth <- setdiff(Ls, L)
        cs <- sprintf("%s - (%s)/%d", make.names(paste0(L, "_d", d)), paste(make.names(paste0(oth, "_d", d)), collapse = " + "), length(oth))
        cm <- makeContrasts(contrasts = cs, levels = design)
        tt <- topTable(eBayes(contrasts.fit(fit, cm), trend = trend), number = Inf, sort.by = "none")
        lf <- setNames(tt$logFC, rownames(tt))
        for (sn in names(SETS)) {
          st <- SETS[[sn]]; st <- st[st$symbol %in% names(lf), ]
          if (nrow(st) < 3) next
          tgt <- sub(" .*", "", sub("^(ScoreCard|Canonical): ", "", sn))
          if (!tgt %in% LINS) next
          if (tgt != L) next
          agree <- sum(sign(lf[st$symbol]) == st$sgn)
          res[[paste(d, L, sn)]] <- data.frame(dataset = ds$id, design = ds$design, day = d, lineage = L, set = sn,
                                               n = nrow(st), sign_agreement = agree / nrow(st),
                                               binom_p = binom.test(agree, nrow(st), 0.5)$p.value,
                                               mean_signed_lfc = mean(lf[st$symbol] * st$sgn),
                                               wilcox_p = suppressWarnings(wilcox.test(lf[st$symbol] * st$sgn, lf[!names(lf) %in% st$symbol])$p.value))
        }

        cols <- which(ss$day == d & ss$lineage %in% Ls)
        Dm <- LX[, cols, drop = FALSE] - rowMeans(LX[, cols, drop = FALSE])
        for (pn in c("ScoreCard", "Canonical")) {
          st <- SETS[[paste0(pn, ": ", L)]]; if (is.null(st)) next
          st <- st[st$symbol %in% rownames(Dm), ]; if (nrow(st) < 2) next
          sc <- colMeans(Dm[st$symbol, , drop = FALSE] * st$sgn)
          lab <- ss$lineage[cols]
          scores[[paste(d, L, pn)]] <- data.frame(dataset = ds$id, day = d, lineage = L, panel = pn, n_genes = nrow(st),
                                                  n_lineage = sum(lab == L), n_other = sum(lab != L),
                                                  AUC_vs_other_lineages = auc(sc[lab == L], sc[lab != L]),
                                                  wilcox_p_greater = suppressWarnings(tryCatch(
                                                    wilcox.test(sc[lab == L], sc[lab != L], alternative = "greater")$p.value,
                                                    error = function(e) NA_real_)))
        }
      }
    }
  } else {
    base <- unique(ss$grp[ss$day == min(ss$day)])
    if (length(base) != 1) stop("time_course needs one baseline group (lowest day)")
    for (gg in setdiff(levels(g), base)) {
      cm <- makeContrasts(contrasts = sprintf("%s - %s", gg, base), levels = design)
      tt <- topTable(eBayes(contrasts.fit(fit, cm), trend = trend), number = Inf, sort.by = "none")
      lf <- setNames(tt$logFC, rownames(tt))
      dd <- unique(ss$day[ss$grp == gg])
      for (sn in names(SETS)) {
        st <- SETS[[sn]]; st <- st[st$symbol %in% names(lf), ]
        if (nrow(st) < 3) next
        res[[paste(gg, sn)]] <- data.frame(dataset = ds$id, design = ds$design, day = dd, lineage = ds$lineage, set = sn,
                                           n = nrow(st), sign_agreement = mean(sign(lf[st$symbol]) == st$sgn),
                                           binom_p = NA, mean_signed_lfc = mean(lf[st$symbol] * st$sgn),
                                           wilcox_p = suppressWarnings(wilcox.test(lf[st$symbol] * st$sgn, lf[!names(lf) %in% st$symbol])$p.value))
      }
    }
  }
  list(res = bind_rows(res), scores = bind_rows(scores))
}

all_res <- list(); all_sc <- list()
for (ds in DATASETS) {
  r <- tryCatch(run_one(ds), error = function(e) { log_step(STEP, sprintf("%s skipped: %s", ds$id, e$message)); NULL })
  if (!is.null(r)) { all_res[[ds$id]] <- r$res; all_sc[[ds$id]] <- r$scores }
}
res_df <- bind_rows(all_res); sc_df <- bind_rows(all_sc)
if (nrow(res_df)) {
  write.csv(res_df, file.path(OUT, "15G_external_set_tests.csv"), row.names = FALSE)

  tc <- res_df %>% filter(design == "time_course", grepl("biomarkers Up", set)) %>%
    mutate(set_lineage = sub(" .*", "", set), own = set_lineage == lineage)
  if (nrow(tc)) {
    write.csv(tc, file.path(OUT, "15G_timecourse_specificity.csv"), row.names = FALSE)
    tc_rank <- tc %>% group_by(dataset, lineage, day) %>%
      summarise(own_mean_lfc = mean_signed_lfc[own][1],
                best_other_mean_lfc = max(mean_signed_lfc[!own]),
                own_rank_of_3 = 1L + sum(mean_signed_lfc[!own] > mean_signed_lfc[own][1]),
                .groups = "drop") %>%
      mutate(own_minus_best_other = own_mean_lfc - best_other_mean_lfc) %>% arrange(dataset, day)
    write.csv(tc_rank, file.path(OUT, "15G_timecourse_own_rank.csv"), row.names = FALSE)
    p <- ggplot(tc, aes(factor(day), mean_signed_lfc, fill = set_lineage)) +
      geom_col(position = position_dodge(0.8), width = 0.75) + facet_wrap(~ dataset, scales = "free_x") +
      scale_fill_manual(values = c(Adi = "#E64B35", Ost = "#4DBBD5", Cho = "#00A087")) +
      labs(x = "Day of induction (vs day 0)", y = "Mean log2FC of biomarker set (top 50 Up)", fill = "Biomarkers of") + theme15
    save_cross_fig(p, "15G_timecourse_specificity", FIG_SUB, width = 9, height = 4)
  }
}
if (nrow(sc_df)) {
  write.csv(sc_df, file.path(OUT, "15G_external_identity_AUC.csv"), row.names = FALSE)

  ml <- sc_df %>% filter(dataset %in% c("GSE204847", "GSE37521_ML"))
  if (nrow(ml)) {
    p2 <- ggplot(ml, aes(lineage, AUC_vs_other_lineages, fill = panel)) +
      geom_col(position = position_dodge(0.8), width = 0.7) + facet_wrap(~ dataset) +
      geom_hline(yintercept = 0.5, linetype = 2, colour = "grey40") +
      coord_cartesian(ylim = c(0, 1)) +
      labs(x = "Induced lineage", y = "AUC vs other lineages", fill = "Panel") +
      theme15
    save_cross_fig(p2, "15G_multilineage_identity_AUC", FIG_SUB, width = 7.5, height = 3.4)
  }
}
match_df <- bind_rows(MATCH_LOG)
if (nrow(match_df)) write.csv(match_df, file.path(OUT, "15G_gene_matching_log.csv"), row.names = FALSE)
sink(file.path(OUT, "15G_SUMMARY.txt"))
cat("15G external RNA-seq validation\n---\n")
print(as.data.frame(res_df), row.names = FALSE); cat("\nIdentity AUC:\n"); print(as.data.frame(sc_df), row.names = FALSE)
if (exists("tc_rank")) { cat("\nTime courses: rank of own-lineage set among three lineage sets:\n"); print(as.data.frame(tc_rank), row.names = FALSE) }
if (nrow(match_df)) { cat("\nGene matching (n_set / in matrix / after filter):\n")
  print(as.data.frame(match_df[, c("dataset", "set", "n_set", "n_in_matrix", "n_after_filter")]), row.names = FALSE) }
sink()
log_step(STEP, "15G done")
