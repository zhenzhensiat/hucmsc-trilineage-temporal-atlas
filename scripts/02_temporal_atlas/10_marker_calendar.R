# Sample-level separation margins, Tier 1 single-gene criteria, and window-specific marker calendar.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
select <- dplyr::select; filter <- dplyr::filter
STEP <- "15P2"; FIG_SUB <- "15P2_Atlas"
OUT <- file.path(CROSS_DATA, "15P2"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d")
MARGIN_MIN <- 1; FREQ_MIN <- 0.8; TPM_MIN <- 10

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; SYM <- J$SYM; GENES <- J$GENES; lr <- J$lr_long
core_ids <- c(J$core_up, J$core_down); GC <- J$GC_GENES
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
LT <- log2(tpm + 0.1)

rec <- read.csv(file.path(CROSS_DATA, "15B", "15B_recommended_refs_by_scope.csv"), stringsAsFactors = FALSE)
refs <- lapply(LINS, function(L) { x <- unlist(rec[rec$scope == paste0("Lineage_", L), c("ens1", "ens2")]); x[!is.na(x) & x %in% rownames(tpm)] })
names(refs) <- LINS
layer <- read.csv(file.path(CROSS_DATA, "15K2", "15K2_gene_layers.csv"), stringsAsFactors = FALSE) %>% select(lineage, ensembl_id, layer)
mf <- read.csv(gzfile(file.path(CROSS_DATA, "15M", "15M_per_timepoint_selection_freq.csv.gz")), stringsAsFactors = FALSE) %>%
  select(ensembl_id, lineage, time, selection_freq_tp, lr_full)

ref_level <- sapply(seq_len(ncol(tpm)), function(j) mean(LT[refs[[as.character(cd$Lineage[j])]], j]))
NX <- sweep(LT, 2, ref_level)

dX_for <- function(tp) {
  ind <- which(cd$Treatment == "Induced" & cd$Time == tp)
  D <- NX[, ind, drop = FALSE]
  for (M in LINS) {
    cols <- which(as.character(cd$Lineage[ind]) == M)
    ctl <- which(cd$Lineage == M & cd$Treatment == "Control" & cd$Time == tp)
    D[, cols] <- D[, cols, drop = FALSE] - rowMeans(NX[, ctl, drop = FALSE])
  }
  list(D = D, lin = as.character(cd$Lineage[ind]))
}
margin_for <- function(L, tp, s) {
  d <- dX_for(tp); Y <- d$D * s
  isL <- d$lin == L
  apply(Y[, isL, drop = FALSE], 1, min) - apply(Y[, !isL, drop = FALSE], 1, max)
}

rows <- list()
for (L in LINS) for (tp in TPS) {
  g <- lr %>% filter(lineage == L, time == tp, LR_did) %>% select(ensembl_id, direction, own_lfc, did_min, own_padj)
  if (!nrow(g)) next
  mU <- margin_for(L, tp, 1); mD <- margin_for(L, tp, -1)
  sgn <- ifelse(g$direction == "Up", 1, -1)
  margin <- ifelse(sgn > 0, mU[g$ensembl_id], mD[g$ensembl_id])
  ii <- which(cd$Lineage == L & cd$Treatment == "Induced" & cd$Time == tp)
  cc <- which(cd$Lineage == L & cd$Treatment == "Control" & cd$Time == tp)
  tpm_ind <- rowMeans(tpm[g$ensembl_id, ii, drop = FALSE]); tpm_ctl <- rowMeans(tpm[g$ensembl_id, cc, drop = FALSE])
  rows[[paste(L, tp)]] <- data.frame(lineage = L, time = tp, ensembl_id = g$ensembl_id, symbol = sym_of(g$ensembl_id),
    direction = g$direction, own_lfc = g$own_lfc, did_min = g$did_min, padj = g$own_padj, margin = unname(margin),
    tpm_ind = tpm_ind, tpm_ctl = tpm_ctl, tpm_ok = ifelse(sgn > 0, tpm_ind >= TPM_MIN, tpm_ctl >= TPM_MIN),
    in_core = g$ensembl_id %in% core_ids, gc_responsive = sym_of(g$ensembl_id) %in% GC, stringsAsFactors = FALSE)
}
atlas <- bind_rows(rows) %>%
  left_join(mf, by = c("ensembl_id", "lineage", "time")) %>%
  left_join(layer, by = c("ensembl_id", "lineage")) %>%
  mutate(freq_tp = ifelse(is.na(selection_freq_tp), 0, selection_freq_tp),
         tier1 = lr_full %in% TRUE & freq_tp >= FREQ_MIN & margin >= MARGIN_MIN & tpm_ok & !in_core & !gc_responsive)
write.csv(atlas, gzfile(file.path(OUT, "15P2_marker_atlas.csv.gz")), row.names = FALSE)

chk <- atlas %>% group_by(lineage, time, direction) %>%
  summarise(n = n(), frac_margin_pos = mean(margin > 0), frac_margin_ge1 = mean(margin >= MARGIN_MIN),
            median_margin = median(margin), n_tier1 = sum(tier1), .groups = "drop")
write.csv(chk, file.path(OUT, "15P2_margin_check.csv"), row.names = FALSE)

w <- atlas %>% select(lineage, ensembl_id, symbol, time, direction, tier1, margin, tpm_ind, tpm_ctl, layer) %>%
  pivot_wider(id_cols = c(lineage, ensembl_id, symbol, layer), names_from = time,
              values_from = c(tier1, direction, margin), values_fill = list(tier1 = FALSE))
col <- function(x, nm) if (nm %in% names(x)) x[[nm]] else rep(NA, nrow(x))
w <- w %>% mutate(
  t4 = col(., "tier1_4d") %in% TRUE, t7 = col(., "tier1_7d") %in% TRUE,
  t14 = col(., "tier1_14d") %in% TRUE, t21 = col(., "tier1_21d") %in% TRUE,
  same14_21 = col(., "direction_14d") == col(., "direction_21d"),
  same4_21 = col(., "direction_4d") == col(., "direction_21d"),
  early = t4,
  stable = t14 & t21 & same14_21 %in% TRUE,
  durable = early & stable & same4_21 %in% TRUE & lineage != "Ost",
  min_margin_stable = pmin(col(., "margin_14d"), col(., "margin_21d")),
  min_margin_durable = pmin(col(., "margin_4d"), col(., "margin_14d"), col(., "margin_21d")))
write.csv(w, file.path(OUT, "15P2_gene_windows.csv"), row.names = FALSE)

cnt <- w %>% group_by(lineage) %>% summarise(early = sum(early), stable = sum(stable), durable = sum(durable),
                                              any_tp = sum(t4 | t7 | t14 | t21), .groups = "drop")
write.csv(cnt, file.path(OUT, "15P2_window_counts.csv"), row.names = FALSE)

top_early <- atlas %>% filter(tier1, time == "4d") %>% group_by(lineage) %>% slice_max(margin, n = 10, with_ties = FALSE) %>%
  ungroup() %>% mutate(window = "early (4 d)") %>% select(window, lineage, symbol, direction, margin, tpm_ind, tpm_ctl, layer)
top_stable <- w %>% filter(stable) %>% group_by(lineage) %>% slice_max(min_margin_stable, n = 10, with_ties = FALSE) %>%
  ungroup() %>% mutate(window = "stable (14-21 d)", direction = direction_21d, margin = min_margin_stable) %>%
  select(window, lineage, symbol, direction, margin, layer)
top_durable <- w %>% filter(durable) %>% group_by(lineage) %>% slice_max(min_margin_durable, n = 10, with_ties = FALSE) %>%
  ungroup() %>% mutate(window = "durable (4-21 d)", direction = direction_21d, margin = min_margin_durable) %>%
  select(window, lineage, symbol, direction, margin, layer)
top <- bind_rows(top_early, top_stable, top_durable)
write.csv(top, file.path(OUT, "15P2_top10_by_window.csv"), row.names = FALSE)

pf <- file.path(CROSS_DATA, "15C", "15C_scorecard_panel.csv")
if (file.exists(pf)) {
  pan <- read.csv(pf, stringsAsFactors = FALSE) %>% filter(module %in% LINS) %>% select(module, symbol, ensembl_id, sgn)
  pstat <- pan %>% left_join(w %>% select(lineage, ensembl_id, early, stable, durable, min_margin_stable,
                                          starts_with("margin_")), by = c("module" = "lineage", "ensembl_id"))
  write.csv(pstat, file.path(OUT, "15P2_panel_gene_status.csv"), row.names = FALSE)
}

p <- ggplot(atlas, aes(margin, fill = tier1)) + geom_histogram(bins = 50) +
  facet_grid(direction ~ lineage) + geom_vline(xintercept = 0, linetype = 2) + geom_vline(xintercept = MARGIN_MIN, linetype = 3) +
  scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = "#3C5488")) +
  labs(x = "Separation margin (log2 units, ~Cq)", y = "Lineage-resolving genes", fill = "Tier 1") + theme15 + theme(legend.position = "top")
save_cross_fig(p, "15P2_margin_distribution", FIG_SUB, width = 7.5, height = 4.4)

sink(file.path(OUT, "15P2_SUMMARY.txt"))
cat("Window-specific marker calendar summary\n\n")
cat("Self-check (Up and Down should be broadly comparable):\n"); print(as.data.frame(chk), row.names = FALSE)
cat("\nGenes per window (Tier 1):\n"); print(as.data.frame(cnt), row.names = FALSE)
cat("\nTop 10 per window:\n"); print(as.data.frame(top), row.names = FALSE)
if (exists("pstat")) { cat("\nPanel genes under the window criteria:\n"); print(as.data.frame(pstat), row.names = FALSE) }
sink()
log_step(STEP, "15P2 done")
