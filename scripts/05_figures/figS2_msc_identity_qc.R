# Generate Additional file 1 Fig. S2: transcriptomic ISCT MSC identity and canonical marker trajectories.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))
source(file.path(REPO_DIR, "R", "nature_style.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
select <- dplyr::select; filter <- dplyr::filter
SUP_SUB <- "supplementary_figures"
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")
LIN_DIR <- c(Adi = "AdipoMSC", Ost = "OstMSC", Cho = "ChoMSC")
LIN_LAB <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
cd <- J$coldata

load_unfiltered_tpm <- function() {
  tpm_l <- list(); sym_l <- list()
  for (L in LINS) {
    rd <- file.path(BASE_DIR, LIN_DIR[[L]], "data_raw")
    dd <- file.path(BASE_DIR, LIN_DIR[[L]], "data")
    ft <- list.files(rd, pattern = "_all_tpm\\.tsv$", full.names = TRUE)[1]
    fa <- list.files(rd, pattern = "_gene_annotation\\.tsv$", full.names = TRUE)[1]
    si_f <- file.path(dd, "sample_info.rds")
    ga_f <- file.path(dd, "gene_annotation.rds")
    if (is.na(ft) || !file.exists(si_f)) return(NULL)
    si <- readRDS(si_f)
    tp <- as.matrix(read.delim(ft, row.names = 1, check.names = FALSE)[, rownames(si), drop = FALSE])
    colnames(tp) <- paste0(L, "_", rownames(si))
    tpm_l[[L]] <- tp
    if (file.exists(ga_f)) {
      ga <- readRDS(ga_f)
      if (all(c("ensembl_gene_id", "hgnc_symbol") %in% colnames(ga))) {
        sym_l[[L]] <- data.frame(ensembl_id = ga$ensembl_gene_id, symbol = ga$hgnc_symbol, stringsAsFactors = FALSE)
      }
    } else if (!is.na(fa)) {
      ga <- read.delim(fa, stringsAsFactors = FALSE)
      c_ens <- intersect(c("ensembl_gene_id", "ensembl_id", "gene_id"), colnames(ga))[1]
      c_sym <- intersect(c("hgnc_symbol", "symbol", "gene_name"), colnames(ga))[1]
      if (!is.na(c_ens) && !is.na(c_sym)) {
        sym_l[[L]] <- data.frame(ensembl_id = ga[[c_ens]], symbol = ga[[c_sym]], stringsAsFactors = FALSE)
      }
    }
  }
  common <- Reduce(intersect, lapply(tpm_l, rownames))
  mat <- do.call(cbind, lapply(tpm_l, function(m) m[common, , drop = FALSE]))
  mat <- mat[, rownames(cd), drop = FALSE]
  sym_df <- bind_rows(sym_l)
  sym_vec <- if (nrow(sym_df)) {
    sym_df <- sym_df[!duplicated(sym_df$ensembl_id), ]
    setNames(sym_df$symbol, sym_df$ensembl_id)
  } else J$SYM
  list(tpm = mat, sym = sym_vec)
}

raw_obj <- tryCatch(load_unfiltered_tpm(), error = function(e) NULL)
tpm_use <- if (!is.null(raw_obj)) raw_obj$tpm else J$tpm
sym_use <- if (!is.null(raw_obj)) raw_obj$sym else J$SYM
if (is.null(raw_obj)) log_step("FIGS1", "Using filtered joint TPM matrix (unfiltered TSVs not found; unexpressed genes plotted as 0)")

get_gene_tpm <- function(sym_name) {
  hits <- names(sym_use)[!is.na(sym_use) & sym_use == sym_name]
  hits <- intersect(hits, rownames(tpm_use))
  if (!length(hits)) return(rep(0, ncol(tpm_use)))
  if (length(hits) == 1) return(as.numeric(tpm_use[hits[1], ]))
  best <- hits[which.max(rowMeans(tpm_use[hits, , drop = FALSE]))]
  as.numeric(tpm_use[best, ])
}

isct_spec <- data.frame(
  symbol = c("NT5E", "THY1", "ENG", "PTPRC", "CD34", "CD14", "CD79A", "HLA-DRA"),
  label  = c("NT5E\n(CD73)", "THY1\n(CD90)", "ENG\n(CD105)",
             "PTPRC\n(CD45)", "CD34", "CD14", "CD79A", "HLA-DRA"),
  group  = c(rep("ISCT positive", 3), rep("ISCT negative", 5)),
  stringsAsFactors = FALSE
)
ctl_idx <- which(as.character(cd$Treatment) == "Control")
isct_df <- bind_rows(lapply(seq_len(nrow(isct_spec)), function(i) {
  vals <- get_gene_tpm(isct_spec$symbol[i])[ctl_idx]
  data.frame(
    label = isct_spec$label[i],
    group = isct_spec$group[i],
    lineage = LIN_LAB[as.character(cd$Lineage[ctl_idx])],
    tpm = vals,
    log2_tpm = log2(vals + 0.1),
    stringsAsFactors = FALSE
  )
})) %>%
  mutate(label = factor(label, levels = isct_spec$label),
         group = factor(group, levels = c("ISCT positive", "ISCT negative")),
         lineage = factor(lineage, levels = LIN_LAB[LINS]))

isct_med <- isct_df %>% group_by(group, label) %>%
  summarise(med_tpm = median(tpm), med_log2 = median(log2_tpm), .groups = "drop")
log_step("FIGS1", paste("Control median TPMs:",
                        paste(sprintf("%s=%.2f", gsub("\n", " ", isct_med$label), isct_med$med_tpm), collapse = ", ")))

ps1a <- ggplot(isct_df, aes(label, log2_tpm, colour = lineage)) +
  geom_hline(yintercept = log2(1.1), linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_point(position = position_jitter(width = 0.18, height = 0, seed = 42), size = 1.0, alpha = 0.72) +
  stat_summary(aes(group = label), fun = median, fun.min = median, fun.max = median,
               geom = "crossbar", width = 0.55, linewidth = 0.45, colour = NAT_PAL$ink,
               inherit.aes = TRUE, show.legend = FALSE) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = NAT_PAL$lineage, name = "Control series") +
  labs(x = NULL, y = "Expression, log2(TPM + 0.1)",
       title = "Transcriptomic ISCT MSC identity markers in uninduced controls (n = 36)", tag = "a") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left",
        axis.text.x = element_text(size = 6.0))

canon_spec <- data.frame(
  target_lin = rep(c("Adi", "Ost", "Cho"), each = 4),
  symbol = c("PPARG", "PLIN1", "FABP4", "ADIPOQ",
             "RUNX2", "ALPL", "SPP1", "BGLAP",
             "SOX9", "COL11A1", "COL2A1", "ACAN"),
  stringsAsFactors = FALSE
)
canon_spec$panel_lab <- factor(paste0(canon_spec$symbol, " (", canon_spec$target_lin, ")"),
                               levels = paste0(canon_spec$symbol, " (", canon_spec$target_lin, ")"))

c_pts <- bind_rows(lapply(seq_len(nrow(canon_spec)), function(i) {
  vals <- get_gene_tpm(canon_spec$symbol[i])
  d <- data.frame(
    panel_lab = canon_spec$panel_lab[i],
    target_lin = canon_spec$target_lin[i],
    sample_lin = as.character(cd$Lineage),
    treatment = as.character(cd$Treatment),
    time = as.character(cd$Time),
    log2_tpm = log2(vals + 0.1),
    stringsAsFactors = FALSE
  )
  d %>% filter(treatment == "Induced" | sample_lin == target_lin) %>%
    mutate(series = ifelse(treatment == "Induced", LIN_LAB[sample_lin], "Own control"))
})) %>%
  mutate(time = factor(time, levels = TPS),
         series = factor(series, levels = c("Adipogenic", "Osteogenic", "Chondrogenic", "Own control")))

c_sum <- c_pts %>%
  group_by(panel_lab, series, time) %>%
  summarise(m = mean(log2_tpm), se = sd(log2_tpm) / sqrt(n()), .groups = "drop")

ps1b <- ggplot(c_sum, aes(time, m, colour = series, linetype = series, group = series)) +
  geom_point(data = c_pts, aes(time, log2_tpm, colour = series), inherit.aes = FALSE,
             position = position_jitter(width = 0.14, height = 0, seed = 42),
             size = 0.65, alpha = 0.50, show.legend = FALSE) +
  geom_line(linewidth = 0.55) +
  geom_point(size = 0.95) +
  geom_errorbar(aes(ymin = m - se, ymax = m + se), width = 0.14, linewidth = 0.25, linetype = "solid") +
  facet_wrap(~ panel_lab, nrow = 3, ncol = 4, scales = "free_y") +
  scale_colour_manual(values = c(NAT_PAL$lineage, "Own control" = NAT_PAL$ctrl), name = NULL) +
  scale_linetype_manual(values = c(Adipogenic = "solid", Osteogenic = "solid", Chondrogenic = "solid", "Own control" = "dashed"), name = NULL) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  labs(x = "Day", y = "Expression, log2(TPM + 0.1)",
       title = "Canonical and terminal lineage markers across induced lineages and own controls", tag = "b") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left",
        strip.text = element_text(size = 6.0, face = "bold.italic")) +
  guides(colour = guide_legend(nrow = 1))

figs2 <- (ps1a / ps1b) + plot_layout(heights = c(0.62, 1.38))
save_nature_fig(figs2, "FigS2_msc_identity_qc", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 158)
log_step("FIGS2", "Additional file 1 Fig. S2 saved")
