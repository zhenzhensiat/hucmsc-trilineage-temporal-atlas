# Generate Additional file 1 supplementary figures Fig. S3, S5, S6, S7, S8, S10, and S11.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))
source(file.path(REPO_DIR, "R", "nature_style.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
select <- dplyr::select; filter <- dplyr::filter
SUP_SUB <- "supplementary_figures"
TPS <- c("4d", "7d", "14d", "21d")
LINS <- c("Adi", "Ost", "Cho")
LIN_LAB <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")
LAYERS <- c("persistent or recurrent", "late (14-21 d)", "attenuated", "confirmed transient", "reversed")

qc_j <- read.csv(file.path(CROSS_DATA, "15A", "15A_QC_joint_vs_single_model.csv"), stringsAsFactors = FALSE) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS))
ps3a <- ggplot(qc_j, aes(time, pearson_r, colour = lineage, group = lineage)) +
  geom_line(linewidth = 0.65) +
  geom_point(size = 2.0) +
  geom_text(aes(label = sprintf("%.3f", pearson_r)), vjust = -1.05, size = 2.0, show.legend = FALSE) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_colour_manual(values = NAT_PAL$lineage, guide = "none") +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(limits = c(0.93, 1.025), breaks = c(0.94, 0.96, 0.98, 1.00)) +
  labs(x = "Day", y = "Pearson r (induced log2FC)",
       title = "Joint vs per-lineage DESeq2 concordance", tag = "a") +
  theme_nature()

qc_c <- read.csv(file.path(CROSS_DATA, "15A", "15A_QC_control_series_batch.csv"), stringsAsFactors = FALSE) %>%
  mutate(time = factor(time, levels = TPS),
         pair = factor(pair, levels = c("Adi-Ost", "Adi-Cho", "Ost-Cho")))
ps3b <- ggplot(qc_c, aes(time, n_diff, fill = pair)) +
  geom_col(position = position_dodge(0.76), width = 0.66) +
  geom_text(aes(label = scales::comma(n_diff)), position = position_dodge(0.76),
            vjust = -0.35, size = 1.9, colour = NAT_PAL$ink) +
  scale_fill_manual(values = NAT_PAL$pair_conv[c("Adi-Ost", "Adi-Cho", "Ost-Cho")], name = NULL) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.16))) +
  labs(x = "Day", y = "DEGs between control series",
       title = "Pairwise differences among uninduced controls", tag = "b") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")

figs3 <- (ps3a | ps3b) + plot_layout(widths = c(1.18, 1.00))
save_nature_fig(figs3, "FigS3_joint_model_qc", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 78)
log_step("FIGS", "Additional file 1 Fig. S3 saved")

tf <- read.csv(file.path(CROSS_DATA, "15Q", "15Q_tf_activity.csv"), stringsAsFactors = FALSE)
top30 <- tf %>% group_by(source) %>% summarise(s = sd(score, na.rm = TRUE), .groups = "drop") %>%
  slice_max(s, n = 30, with_ties = FALSE) %>% pull(source)
tf_ord <- tf %>% filter(source %in% top30) %>%
  group_by(source) %>% slice_max(abs(score), n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(lr = match(lineage, LINS), tr = match(time, TPS)) %>%
  arrange(lr, tr, desc(score)) %>% pull(source)
tf_df <- tf %>% filter(source %in% top30) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS),
         source = factor(source, levels = rev(tf_ord)))
lim_tf <- max(4, quantile(abs(tf_df$score), 0.99, na.rm = TRUE))
figs5 <- ggplot(tf_df, aes(time, source, fill = pmax(pmin(score, lim_tf), -lim_tf))) +
  geom_tile(colour = "white", linewidth = 0.30) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_fill_gradient2(low = NAT_PAL$hm_low, mid = NAT_PAL$hm_mid, high = NAT_PAL$hm_high,
                       midpoint = 0, limits = c(-lim_tf, lim_tf), name = "TF activity\n(ULM score)") +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  labs(x = "Day", y = NULL, title = "Top 30 variable inferred transcription-factor activities (DiD)") +
  theme_nature(grid_y = FALSE) +
  theme(axis.text.y = element_text(size = 5.8), legend.position = "right")
save_nature_fig(figs5, "FigS5_tf_activity_top30", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 132)
log_step("FIGS", "Additional file 1 Fig. S5 saved")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
lr_active <- J$lr_long %>% filter(LR_did) %>% select(lineage, ensembl_id, time) %>%
  mutate(lineage = as.character(lineage), time = as.character(time))
mf <- read.csv(gzfile(file.path(CROSS_DATA, "15M", "15M_per_timepoint_selection_freq.csv.gz")), stringsAsFactors = FALSE)
ly <- read.csv(file.path(CROSS_DATA, "15K2", "15K2_gene_layers.csv"), stringsAsFactors = FALSE) %>%
  select(lineage, ensembl_id, layer)
s6a_df <- lr_active %>%
  left_join(mf %>% select(lineage, ensembl_id, time, selection_freq_tp), by = c("lineage", "ensembl_id", "time")) %>%
  mutate(freq = ifelse(is.na(selection_freq_tp), 0, selection_freq_tp),
         lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS))
ps6a <- ggplot(s6a_df, aes(time, freq, fill = lineage)) +
  geom_hline(yintercept = 0.8, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_violin(alpha = 0.72, linewidth = 0.25, scale = "width", trim = TRUE, show.legend = FALSE) +
  geom_boxplot(width = 0.16, outlier.size = 0.35, fill = "white", linewidth = 0.28, show.legend = FALSE) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_fill_manual(values = NAT_PAL$lineage) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(limits = c(0, 1.03), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  labs(x = "Day", y = "Per-day reselection freq.",
       title = "Per-day replicate-subsample reproducibility (50 subsamples)", tag = "a") +
  theme_nature()

f15 <- read.csv(gzfile(file.path(CROSS_DATA, "15F", "15F_selection_frequency.csv.gz")), stringsAsFactors = FALSE) %>%
  select(lineage, ensembl_id, selection_freq)
s6b_df <- ly %>%
  left_join(f15, by = c("lineage", "ensembl_id")) %>%
  mutate(freq = ifelse(is.na(selection_freq), 0, selection_freq),
         lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         layer = factor(layer, levels = LAYERS)) %>%
  group_by(lineage, layer) %>%
  summarise(med = median(freq), q25 = quantile(freq, 0.25), q75 = quantile(freq, 0.75), .groups = "drop")
log_step("FIGS6B", paste(sprintf("%s|%s=%.3f(%.3f-%.3f)", s6b_df$lineage, s6b_df$layer, s6b_df$med, s6b_df$q25, s6b_df$q75), collapse = "; "))
ps6b <- ggplot(s6b_df, aes(layer, med, colour = layer)) +
  geom_hline(yintercept = 0.8, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_linerange(aes(ymin = q25, ymax = q75), linewidth = 1.3, alpha = 0.45) +
  geom_point(size = 2.3) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_colour_manual(values = NAT_PAL$layers, guide = "none") +
  scale_x_discrete(labels = c("Persist.", "Late", "Atten.", "Trans.", "Rev.")) +
  scale_y_continuous(limits = c(0, 1.04), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  labs(x = NULL, y = "Multi-day reselection (median, IQR)",
       title = "Multi-day reselection frequency across temporal layers", tag = "b") +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 22, hjust = 1, size = 6.0))

figs6 <- (ps6a / ps6b) + plot_layout(heights = c(1.05, 1.00))
save_nature_fig(figs6, "FigS6_subsample_stability", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 118)
log_step("FIGS", "Additional file 1 Fig. S6 saved")

bud <- read.csv(file.path(CROSS_DATA, "15O2", "15O2_budget_lmg_magnitude.csv"), stringsAsFactors = FALSE) %>%
  pivot_longer(c(lmg_drift, lmg_shared, lmg_specific), names_to = "component", values_to = "share") %>%
  mutate(component = factor(recode(component, lmg_drift = "Culture-time drift",
                                   lmg_shared = "Shared response", lmg_specific = "Lineage-specific"),
                            levels = c("Culture-time drift", "Shared response", "Lineage-specific")),
         lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS),
         analysis = factor(recode(analysis, `three lineages` = "Three lineages", `Adi-Cho pair` = "Adi-Cho pair"),
                           levels = c("Three lineages", "Adi-Cho pair")),
         ss_part = share * SS_total / 1000)
ps7a <- ggplot(bud, aes(time, ss_part, fill = component)) +
  geom_col(width = 0.66) +
  facet_grid(analysis ~ lineage, scales = "free_y") +
  scale_fill_manual(values = c(`Culture-time drift` = NAT_PAL$budget[["drift"]],
                               `Shared response` = NAT_PAL$budget[["shared"]],
                               `Lineage-specific` = NAT_PAL$budget[["specific"]]), name = NULL) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Day", y = "LMG sum of squares (\u00d71,000)",
       title = "Absolute LMG variance budget across three-way and Adi\u2013Cho scopes", tag = "a") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")

pw <- read.csv(file.path(CROSS_DATA, "15O2", "15O2_pairwise_resolving_fraction.csv"), stringsAsFactors = FALSE) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         versus = factor(LIN_LAB[versus], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS))
ps7b <- ggplot(pw, aes(time, frac_resolving, colour = versus, group = versus)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_colour_manual(values = NAT_PAL$lineage, name = "Versus") +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.02)) +
  labs(x = "Day", y = "Induced DEGs resolving",
       title = "Pairwise lineage-resolving fraction of induced DEGs", tag = "b") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")

figs7 <- (ps7a / ps7b) + plot_layout(heights = c(1.35, 1.00))
save_nature_fig(figs7, "FigS7_variance_magnitude", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 138)
log_step("FIGS", "Additional file 1 Fig. S7 saved")

aw <- read.csv(file.path(CROSS_DATA, "15D", "15D1_airway_set_tests.csv"), stringsAsFactors = FALSE) %>%
  filter(set %in% c("Shared core: All Up", "Shared core: All Down", "ScoreCard: Exposure",
                    "ScoreCard: Adi", "ScoreCard: Ost", "ScoreCard: Cho")) %>%
  mutate(set_lab = recode(set,
                          `Shared core: All Up` = "Shared core (Up)",
                          `Shared core: All Down` = "Shared core (Down)",
                          `ScoreCard: Exposure` = "Glucocorticoid controls",
                          `ScoreCard: Adi` = "Composite: Adi",
                          `ScoreCard: Ost` = "Composite: Ost",
                          `ScoreCard: Cho` = "Composite: Cho"),
         set_lab = factor(set_lab, levels = rev(c("Glucocorticoid controls", "Shared core (Up)",
                                                  "Shared core (Down)", "Composite: Adi",
                                                  "Composite: Ost", "Composite: Cho"))),
         dir_col = ifelse(mean_lfc >= 0, "Up", "Down"))
ps8a <- ggplot(aw, aes(mean_lfc, set_lab, fill = dir_col)) +
  geom_vline(xintercept = 0, colour = "#555555", linewidth = 0.35) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_text(aes(label = sprintf("n=%d", n_found), hjust = ifelse(mean_lfc >= 0, -0.15, 1.15)),
            size = 2.0, colour = NAT_PAL$ink) +
  scale_fill_manual(values = c(Up = NAT_PAL$direction[["up"]], Down = NAT_PAL$direction[["down"]])) +
  scale_x_continuous(expand = expansion(mult = c(0.18, 0.22))) +
  labs(x = "Mean log2FC (dex vs untreated)", y = NULL,
       title = "Dexamethasone airway cells (GSE52778)", tag = "a") +
  theme_nature(grid_y = FALSE) +
  theme(panel.grid.major.x = element_line(colour = NAT_PAL$grid, linewidth = 0.25))

g80m <- read.csv(file.path(CROSS_DATA, "15D", "15D2_GSE80614_module_scores.csv"), stringsAsFactors = FALSE) %>%
  filter(stage == "late", set %in% c("Shared core: All Up", "Shared core: All Down", "ScoreCard: Exposure")) %>%
  mutate(set_lab = factor(recode(set,
                                 `Shared core: All Up` = "Shared core\n(Up)",
                                 `Shared core: All Down` = "Shared core\n(Down)",
                                 `ScoreCard: Exposure` = "Glucocorticoid\ncontrols"),
                          levels = c("Glucocorticoid\ncontrols", "Shared core\n(Up)", "Shared core\n(Down)")),
         lineage = factor(LIN_LAB[lineage], levels = c("Adipogenic", "Osteogenic")))
ps8b <- ggplot(g80m, aes(lineage, score, fill = lineage)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.78, linewidth = 0.32) +
  geom_jitter(width = 0.14, size = 0.9, alpha = 0.75, show.legend = FALSE) +
  facet_wrap(~ set_lab, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = NAT_PAL$lineage[c("Adipogenic", "Osteogenic")], name = NULL) +
  scale_x_discrete(labels = c("Adi", "Ost")) +
  labs(x = "GSE80614 late BM-MSCs (72\u201396 h)", y = "Module score (log2 vs 0 h)",
       title = "Shared core in bone marrow MSCs (GSE80614)", tag = "b") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")

figs8 <- (ps8a | ps8b) + plot_layout(widths = c(1.00, 1.32))
save_nature_fig(figs8, "FigS8_shared_core_replication", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 84)
log_step("FIGS", "Additional file 1 Fig. S8 saved")

lo_c <- read.csv(file.path(CROSS_DATA, "15C", "15C_performance_LOTO.csv"), stringsAsFactors = FALSE) %>%
  mutate(fold = factor(fold, levels = TPS),
         panel_lab = recode(panel,
                            `ScoreCard | pooled refs` = "Composite (pooled refs)",
                            `ScoreCard | GAPDH` = "Composite (GAPDH)",
                            `ScoreCard | global (no ref)` = "Composite (global)",
                            `Canonical | pooled refs` = "Canonical (pooled refs)",
                            `Canonical | GAPDH+ACTB` = "Canonical (GAPDH+ACTB)"),
         panel_lab = factor(panel_lab, levels = c("Composite (pooled refs)", "Composite (GAPDH)",
                                                  "Composite (global)", "Canonical (pooled refs)",
                                                  "Canonical (GAPDH+ACTB)")))
pal_s10 <- c("Composite (pooled refs)" = NAT_PAL$method[["framework"]],
             "Composite (GAPDH)" = NAT_PAL$lineage_short[["Ost"]],
             "Composite (global)" = NAT_PAL$lineage_short[["Cho"]],
             "Canonical (pooled refs)" = NAT_PAL$direction[["up"]],
             "Canonical (GAPDH+ACTB)" = NAT_PAL$method[["conventional"]])
ps10a <- ggplot(lo_c, aes(fold, minAUC_vs_other_lineages, colour = panel_lab, group = panel_lab)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_line(linewidth = 0.65) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = pal_s10, name = NULL) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "Held-out day", y = "Minimum AUC vs other lineages",
       title = "LOTO min AUC across variants", tag = "a") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left") +
  guides(colour = guide_legend(ncol = 2))

ks_df <- read.csv(file.path(CROSS_DATA, "15C", "15C_panel_size_LOTO.csv"), stringsAsFactors = FALSE) %>%
  mutate(heldout = factor(heldout, levels = TPS))
ps10b <- ggplot(ks_df, aes(k, minAUC, colour = heldout, group = heldout)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_line(linewidth = 0.65) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = c(`4d` = NAT_PAL$lineage_short[["Adi"]], `7d` = NAT_PAL$direction[["neutral"]],
                                 `14d` = NAT_PAL$lineage_short[["Ost"]], `21d` = NAT_PAL$lineage_short[["Cho"]]),
                      name = "Held-out") +
  scale_x_continuous(breaks = sort(unique(ks_df$k))) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "Up-regulated genes per lineage (k)", y = "Minimum AUC",
       title = "Panel-size LOTO sensitivity", tag = "b") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left") +
  guides(colour = guide_legend(nrow = 1))

ns_all <- read.csv(file.path(CROSS_DATA, "15C", "15C_noise_robustness.csv"), stringsAsFactors = FALSE) %>%
  mutate(panel_lab = recode(panel,
                            `ScoreCard | pooled refs` = "Composite (pooled refs)",
                            `ScoreCard | GAPDH` = "Composite (GAPDH)",
                            `Canonical | pooled refs` = "Canonical (pooled refs)",
                            `Canonical | GAPDH+ACTB` = "Canonical (GAPDH+ACTB)"),
         panel_lab = factor(panel_lab, levels = c("Composite (pooled refs)", "Composite (GAPDH)",
                                                  "Canonical (pooled refs)", "Canonical (GAPDH+ACTB)")))
ps10c <- ggplot(ns_all, aes(noise_sd_Cq, minAUC_mean, colour = panel_lab, group = panel_lab)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_line(linewidth = 0.65) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = pal_s10, name = NULL) +
  scale_y_continuous(limits = c(0.25, 1.03)) +
  labs(x = "Simulated noise (SD, Cq)", y = "Mean minimum AUC",
       title = "Noise robustness across reference strategies", tag = "c") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left") +
  guides(colour = guide_legend(ncol = 2))

figs10 <- ((ps10a | ps10b) / ps10c) + plot_layout(heights = c(1.05, 1.00))
save_nature_fig(figs10, "FigS10_composite_panel_diagnostics", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 132)
log_step("FIGS", "Additional file 1 Fig. S10 saved")

lo_b <- read.csv(file.path(CROSS_DATA, "15B2", "15B2_LOTO_reference_bias.csv"), stringsAsFactors = FALSE) %>%
  filter((grepl("^Lineage", scope) & ctype == "own") | (grepl("^Pair", scope) & ctype == "dir")) %>%
  mutate(scope = factor(scope,
                        levels = c("Lineage_Adi", "Lineage_Ost", "Lineage_Cho",
                                   "Pair_AdiOst", "Pair_AdiCho", "Pair_OstCho"),
                        labels = c("Adi vs ctrl", "Ost vs ctrl", "Cho vs ctrl",
                                   "Adi vs Ost", "Adi vs Cho", "Ost vs Cho")),
         frame = factor(recode(frame, TPM = "Equal-input (TPM)", DESeq2 = "Composition-corrected (DESeq2)"),
                        levels = c("Equal-input (TPM)", "Composition-corrected (DESeq2)"))) %>%
  transmute(scope, frame, heldout, `Reselected refs` = abs(bias_loto_refs), GAPDH = abs(bias_GAPDH)) %>%
  pivot_longer(c(`Reselected refs`, GAPDH), names_to = "normaliser", values_to = "shift") %>%
  mutate(normaliser = factor(normaliser, levels = c("GAPDH", "Reselected refs")))
ps11a <- ggplot(lo_b, aes(scope, shift, fill = normaliser)) +
  geom_boxplot(position = position_dodge(0.76), width = 0.62, outlier.size = 0.7, linewidth = 0.28) +
  facet_wrap(~ frame, nrow = 1) +
  scale_fill_manual(values = c(GAPDH = NAT_PAL$method[["conventional"]],
                               `Reselected refs` = NAT_PAL$method[["framework"]]), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "|LOTO normalisation shift| (log2)",
       title = "LOTO normalisation shifts in equal-input (TPM) and DESeq2 frames", tag = "a") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left",
        axis.text.x = element_text(angle = 25, hjust = 1, size = 6.0))

off <- read.csv(file.path(CROSS_DATA, "15B2", "15B2_frame_offset_by_contrast.csv"), stringsAsFactors = FALSE) %>%
  filter(ctype == "own") %>%
  mutate(lineage = factor(LIN_LAB[pair], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS))
ps11b <- ggplot(off, aes(time, median_offset_TPM_minus_MOR, fill = lineage)) +
  geom_hline(yintercept = 0, colour = "#555555", linewidth = 0.35) +
  geom_col(position = position_dodge(0.76), width = 0.64) +
  geom_text(aes(label = sprintf("%.2f", median_offset_TPM_minus_MOR),
                vjust = ifelse(median_offset_TPM_minus_MOR >= 0, -0.35, 1.25)),
            position = position_dodge(0.76), size = 2.0, colour = NAT_PAL$ink) +
  scale_fill_manual(values = NAT_PAL$lineage, name = NULL) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(expand = expansion(mult = c(0.16, 0.16))) +
  labs(x = "Day", y = "Median log2FC offset (TPM \u2212 DESeq2)",
       title = "Global transcriptome composition offset between TPM and DESeq2 frames", tag = "b") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")

figs11 <- (ps11a / ps11b) + plot_layout(heights = c(1.15, 1.00))
save_nature_fig(figs11, "FigS11_reference_frames_offsets", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 132)
log_step("FIGS", "Additional file 1 Fig. S11 saved")
