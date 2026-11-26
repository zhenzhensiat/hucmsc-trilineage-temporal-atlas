# Generate Figure 5 (marker calendar, trajectories, composite panel) and supplementary candidate status.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))
source(file.path(REPO_DIR, "R", "nature_style.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count
FIG_SUB <- "main_figures"
SUP_SUB <- "supplementary_figures"
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")
LIN_LAB <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")

atlas <- read.csv(gzfile(file.path(CROSS_DATA, "15P2", "15P2_marker_atlas.csv.gz")), stringsAsFactors = FALSE) %>%
  mutate(lineage_code = lineage,
         lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS))

p5a <- ggplot(atlas, aes(time, margin, fill = lineage)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "#6E7781", linewidth = 0.35) +
  geom_violin(width = 0.78, scale = "width", linewidth = 0.25, colour = "#2C3540", alpha = 0.85) +
  geom_boxplot(width = 0.16, outlier.size = 0.25, fill = "white", linewidth = 0.28, colour = "#2C3540") +
  scale_fill_manual(values = NAT_PAL$lineage, guide = "none") +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  facet_wrap(~ lineage, nrow = 1) +
  labs(x = "Day", y = "Separation margin (log2 units)", title = "Sample-level separation margins", tag = "a") +
  theme_nature()

chk <- read.csv(file.path(CROSS_DATA, "15P2", "15P2_margin_check.csv"), stringsAsFactors = FALSE)
cal <- chk %>% group_by(lineage, time) %>% summarise(n_tier1 = sum(n_tier1), .groups = "drop") %>%
  complete(lineage = LINS, time = TPS, fill = list(n_tier1 = 0)) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = rev(LIN_LAB[LINS])), time = factor(time, levels = TPS),
         label = format(n_tier1, big.mark = ","))
p5b <- ggplot(cal, aes(time, lineage, fill = n_tier1)) +
  geom_tile(colour = "white", linewidth = 0.9) +
  geom_text(aes(label = label, colour = n_tier1 > 280), size = 2.4, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = NAT_PAL$ink)) +
  scale_fill_gradient(low = NAT_PAL$cal_low, high = NAT_PAL$cal_hi, transform = "sqrt",
                      breaks = c(0, 200, 400, 600), name = "Markers",
                      guide = guide_colourbar(barwidth = unit(5, "pt"), barheight = unit(42, "pt"))) +
  scale_x_discrete(labels = c("4", "7", "14", "21"), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Day", y = NULL, title = "Separable marker calendar", tag = "b") +
  theme_nature_heatmap()

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; SYM <- J$SYM
ens_of <- function(s) names(SYM)[match(s, SYM)]

rep_spec <- data.frame(
  window = c("Early (4 d)", "Early (4 d)",
             "Late (14\u201321 d)", "Late (14\u201321 d)", "Late (14\u201321 d)",
             "Durable (4-21 d)", "Durable (4-21 d)"),
  target_lin = c("Adi", "Cho", "Adi", "Ost", "Cho", "Adi", "Cho"),
  symbol = c("NPR3", "KRT17", "LBP", "C4A", "DKK2", "SCARA5", "MGP"),
  stringsAsFactors = FALSE
)
rep_spec$panel_lab <- factor(paste0(rep_spec$window, "\n", rep_spec$symbol, " (", rep_spec$target_lin, ")"),
                             levels = paste0(rep_spec$window, "\n", rep_spec$symbol, " (", rep_spec$target_lin, ")"))

df_rep_pts <- bind_rows(lapply(seq_len(nrow(rep_spec)), function(i) {
  e <- ens_of(rep_spec$symbol[i]); if (is.na(e) || !e %in% rownames(tpm)) return(NULL)
  d <- data.frame(
    panel_lab = rep_spec$panel_lab[i],
    target_lin = rep_spec$target_lin[i],
    sample_lin = as.character(cd$Lineage),
    treatment = as.character(cd$Treatment),
    time = as.character(cd$Time),
    tpm = as.numeric(tpm[e, ]),
    stringsAsFactors = FALSE)
  d %>% filter(treatment == "Induced" | sample_lin == target_lin) %>%
    mutate(series = ifelse(treatment == "Induced", LIN_LAB[sample_lin], "Own control"))
})) %>%
  mutate(time = factor(time, levels = TPS),
         series = factor(series, levels = c("Adipogenic", "Osteogenic", "Chondrogenic", "Own control")))

df_rep <- df_rep_pts %>%
  group_by(panel_lab, series, time) %>%
  summarise(m = mean(tpm), se = sd(tpm) / sqrt(n()), .groups = "drop")

p5c <- ggplot(df_rep, aes(time, m, colour = series, linetype = series, group = series)) +
  geom_point(data = df_rep_pts, aes(time, tpm, colour = series), inherit.aes = FALSE,
             position = position_jitter(width = 0.14, height = 0, seed = 42),
             size = 0.72, alpha = 0.60, show.legend = FALSE) +
  geom_line(linewidth = 0.55) +
  geom_point(size = 1.05) +
  geom_errorbar(aes(ymin = pmax(m - se, 0), ymax = m + se), width = 0.14, linewidth = 0.25, linetype = "solid") +
  facet_wrap(~ panel_lab, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = c(NAT_PAL$lineage, "Own control" = NAT_PAL$ctrl), name = NULL) +
  scale_linetype_manual(values = c(Adipogenic = "solid", Osteogenic = "solid", Chondrogenic = "solid", "Own control" = "dashed"), name = NULL) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  labs(x = "Day", y = "TPM (replicates, mean \u00b1 SE)", title = "Representative window markers across individual cultures", tag = "c") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left",
        strip.text = element_text(size = 5.8, lineheight = 0.92),
        panel.spacing = unit(3.2, "pt")) +
  guides(colour = guide_legend(nrow = 1))

pool <- read.csv(file.path(CROSS_DATA, "15R", "15R_pool_by_layer.csv"), stringsAsFactors = FALSE)
res <- pool %>% filter(layer != "not in joint model") %>% group_by(lineage) %>%
  summarise(total = sum(n), never = sum(n[layer == "responsive, never lineage-resolving"]), .groups = "drop") %>%
  mutate(resolved = (total - never) / total, lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]))

s5 <- read.csv(file.path(CROSS_DATA, "15S", "15S_TableS5_atlas.csv"), stringsAsFactors = FALSE)
pt_uniq <- s5 %>% filter(tier1 %in% TRUE) %>% distinct(lineage, ensembl_id, in_responsive_set) %>%
  group_by(lineage) %>% summarise(frac = mean(in_responsive_set %in% TRUE), .groups = "drop") %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]))

dd <- bind_rows(
  res %>% transmute(lineage, measure = "Responsive genes specific", value = resolved),
  pt_uniq %>% transmute(lineage, measure = "Separable genes in responsive set", value = frac)
)
p5d <- ggplot(dd, aes(lineage, value, fill = measure)) +
  geom_col(position = position_dodge(0.74), width = 0.64) +
  geom_text(aes(label = scales::percent(value, accuracy = 1)), position = position_dodge(0.74), vjust = -0.35, size = 2.15, colour = NAT_PAL$ink) +
  scale_fill_manual(values = c("Responsive genes specific" = NAT_PAL$two_axis[["muted"]],
                               "Separable genes in responsive set" = NAT_PAL$two_axis[["navy"]]), name = NULL) +
  scale_x_discrete(labels = c("Adi", "Ost", "Cho")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.15), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Fraction of genes", title = "Screen vs atlas overlap", tag = "d") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left") +
  guides(fill = guide_legend(ncol = 1))

ns_raw <- read.csv(file.path(CROSS_DATA, "15C", "15C_noise_robustness.csv"), stringsAsFactors = FALSE)
log_step("FIG5", paste("Noise panels available:", paste(unique(ns_raw$panel), collapse = ", ")))
has_same_ref <- all(c("ScoreCard | pooled refs", "Canonical | pooled refs") %in% ns_raw$panel)
if (has_same_ref) {
  ns <- ns_raw %>%
    filter(panel %in% c("ScoreCard | pooled refs", "Canonical | pooled refs")) %>%
    mutate(label = recode(panel,
                          "ScoreCard | pooled refs" = "Composite (pooled refs)",
                          "Canonical | pooled refs" = "Canonical (pooled refs)"))
  col_map <- c("Composite (pooled refs)" = NAT_PAL$method[["framework"]],
               "Canonical (pooled refs)" = NAT_PAL$method[["conventional"]])
} else {
  log_step("FIG5", "Canonical | pooled refs absent in 15C_noise_robustness.csv; re-run 03_composite_panel.R for matched-reference noise curve")
  ns <- ns_raw %>%
    filter(panel %in% c("ScoreCard | pooled refs", "Canonical | GAPDH+ACTB")) %>%
    mutate(label = recode(panel,
                          "ScoreCard | pooled refs" = "Composite (pooled refs)",
                          "Canonical | GAPDH+ACTB"  = "Canonical (GAPDH+ACTB)"))
  col_map <- c("Composite (pooled refs)" = NAT_PAL$method[["framework"]],
               "Canonical (GAPDH+ACTB)"  = NAT_PAL$method[["conventional"]])
}
p5e1 <- ggplot(ns, aes(noise_sd_Cq, minAUC_mean, colour = label, group = label)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
  scale_colour_manual(values = col_map, name = NULL) +
  scale_y_continuous(limits = c(0.25, 1.03)) +
  labs(x = "Simulated noise (SD, Cq)", y = "Minimum AUC", title = "Noise robustness (same refs)", tag = "e") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left") +
  guides(colour = guide_legend(ncol = 1))

lo_f <- file.path(CROSS_DATA, "15C", "15C_performance_LOTO.csv")
lo <- read.csv(lo_f, stringsAsFactors = FALSE) %>%
  filter(panel == "ScoreCard | pooled refs") %>%
  select(fold, Adi = AUC_Adi, Ost = AUC_Ost, Cho = AUC_Cho) %>%
  pivot_longer(-fold, names_to = "lineage", values_to = "AUC") %>%
  mutate(fold = factor(fold, levels = TPS),
         lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]))
p5e2 <- ggplot(lo, aes(fold, AUC, colour = lineage, linetype = lineage, group = lineage)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.7, position = position_dodge(width = 0.18)) +
  scale_colour_manual(values = NAT_PAL$lineage, labels = c(Adipogenic = "Adi", Osteogenic = "Ost", Chondrogenic = "Cho"), name = NULL) +
  scale_linetype_manual(values = c(Adipogenic = "solid", Osteogenic = "solid", Chondrogenic = "22"),
                        labels = c(Adipogenic = "Adi", Osteogenic = "Ost", Chondrogenic = "Cho"), name = NULL) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(limits = c(0, 1.06), breaks = c(0, 0.25, 0.50, 0.75, 1.00)) +
  labs(x = "Held-out day", y = "AUC vs other lineages", title = "Composite LOTO transfer", tag = "f") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left") +
  guides(colour = guide_legend(nrow = 1, keywidth = grid::unit(6, "mm")),
         linetype = guide_legend(nrow = 1, keywidth = grid::unit(6, "mm")))

row1 <- (p5a | p5b) + plot_layout(widths = c(1.22, 1.00))
row3 <- (p5d | p5e1 | p5e2) + plot_layout(widths = c(0.95, 1.00, 1.05))
fig5 <- (row1 / p5c / row3) + plot_layout(heights = c(0.95, 1.12, 1.05))

for (nm in c("a", "b", "c", "d")) {
  save_nature_fig(get(paste0("p5", nm)), paste0("Fig5", nm), FIG_SUB,
                  width_mm = if (nm == "c") NAT_WIDTH_MM else 105, height_mm = 62)
}
save_nature_fig((p5e1 | p5e2) + plot_layout(widths = c(1, 1.08)), "Fig5e", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 62)
save_nature_fig(fig5, "Fig5_marker_calendar", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 186)

cs <- read.csv(file.path(CROSS_DATA, "15R", "15R_candidates_status.csv"), stringsAsFactors = FALSE)
valid_layers <- c("persistent or recurrent", "late (14-21 d)", "attenuated",
                  "confirmed transient", "reversed", "never lineage-resolving")
csl <- cs %>%
  mutate(layer = ifelse(layer %in% valid_layers, layer, "not in joint model")) %>%
  count(layer, source) %>%
  filter(!is.na(layer)) %>%
  mutate(layer = factor(layer, levels = c(valid_layers, "not in joint model")))
ps8 <- ggplot(csl, aes(layer, n, fill = source)) +
  geom_col(width = 0.64) +
  coord_flip() +
  scale_fill_manual(values = c(`Network hub` = NAT_PAL$two_axis[["hub"]],
                               `Sparse selection` = NAT_PAL$two_axis[["sparse"]]), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Lineage-gene entries", title = "Temporal status of 37 within-lineage priority candidates (35 unique)") +
  theme_nature(grid_y = FALSE) +
  theme(panel.grid.major.x = element_line(colour = NAT_PAL$grid, linewidth = 0.25),
        legend.position = "top", legend.justification = "left") +
  guides(fill = guide_legend(nrow = 1))
save_nature_fig(ps8, "FigS9_candidates_status", SUP_SUB, width_mm = 135, height_mm = 70)
log_step("FIG5", "Figure 5 and FigS9 saved")
