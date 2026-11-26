# Generate Figure 4: variance budget, drift-free convergence, and design effects.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))
source(file.path(REPO_DIR, "R", "nature_style.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
select <- dplyr::select; filter <- dplyr::filter
FIG_SUB <- "main_figures"
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")
LIN_LAB <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")

bud <- read.csv(file.path(CROSS_DATA, "15O2", "15O2_budget_lmg_magnitude.csv"), stringsAsFactors = FALSE)
bud3 <- bud %>% filter(analysis == "three lineages")
sh <- bud3 %>%
  select(lineage, time, lmg_drift, lmg_shared, lmg_specific) %>%
  pivot_longer(-c(lineage, time), names_to = "component", values_to = "share") %>%
  mutate(component = factor(sub("lmg_", "", component), levels = c("drift", "shared", "specific")),
         lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS))
mag_df <- bud3 %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         time = factor(time, levels = TPS))

p4a_mag <- ggplot(mag_df, aes(time, induced_rel_Adi4d, fill = lineage)) +
  geom_col(width = 0.56, alpha = 0.85, show.legend = FALSE) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_fill_manual(values = NAT_PAL$lineage) +
  scale_x_discrete(labels = NULL) +
  scale_y_continuous(breaks = c(0, 1), limits = c(0, 1.32), expand = expansion(mult = c(0, 0.04))) +
  labs(x = NULL, y = "Size\n(Adi 4d=1)", title = "Response size and variance budget (LMG)", tag = "a") +
  theme_nature() +
  theme(axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 5.8, lineheight = 0.9),
        plot.margin = margin(2.5, 4.5, 0.5, 3.5, "pt"))

p4a_sh <- ggplot(sh, aes(time, share, fill = component)) +
  geom_col(width = 0.66) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_fill_manual(values = NAT_PAL$budget,
                    labels = c(drift = "Culture-time drift", shared = "Shared response", specific = "Lineage-specific")) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.02), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Day", y = "Share of total change", fill = NULL) +
  theme_nature() +
  theme(strip.background = element_blank(), strip.text = element_blank(),
        legend.position = "bottom", legend.justification = "left",
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(0.5, 4.5, 2.5, 3.5, "pt")) +
  guides(fill = guide_legend(nrow = 1))

p4a <- (p4a_mag / p4a_sh) + plot_layout(heights = c(0.36, 1.0))

vp <- read.csv(file.path(CROSS_DATA, "15A", "15A_variance_partition.csv"), stringsAsFactors = FALSE) %>%
  mutate(time = factor(time, levels = TPS),
         set = factor(set, levels = c("All three", "Adi-Ost", "Ost-Cho", "Adi-Cho")))
vp_end <- vp %>%
  filter(time == "21d") %>%
  mutate(x_end = 4.08,
         y_lab = c("Adi-Ost" = 0.835, "Ost-Cho" = 0.770, "Adi-Cho" = 0.708, "All three" = 0.648)[as.character(set)])
p4b <- ggplot(vp, aes(time, shared_fraction, colour = set, linetype = set, group = set)) +
  geom_line(linewidth = 0.68) + geom_point(size = 1.45) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.12, linewidth = 0.32, linetype = "solid") +
  geom_text(data = vp_end, aes(x = x_end, y = y_lab, label = set, colour = set),
            inherit.aes = FALSE, hjust = 0, size = 2.15, fontface = "bold") +
  scale_colour_manual(values = NAT_PAL$pair_conv, guide = "none") +
  scale_linetype_manual(values = NAT_LTY$pair_conv, guide = "none") +
  scale_x_discrete(labels = c("4", "7", "14", "21"), expand = expansion(add = c(0.25, 1.30))) +
  scale_y_continuous(labels = scales::percent, limits = c(0.32, 0.89)) +
  labs(x = "Day", y = "Shared response variance",
       title = "Drift-free lineage convergence", tag = "b") +
  theme_nature()

cap <- read.csv(file.path(CROSS_DATA, "15K", "15K_single_timepoint_capture.csv"), stringsAsFactors = FALSE) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]), time = factor(time, levels = TPS))
p4c <- ggplot(cap, aes(time, frac, colour = lineage, group = lineage)) +
  geom_line(linewidth = 0.65) + geom_point(size = 1.5) +
  scale_colour_manual(values = NAT_PAL$lineage, guide = "none") +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  facet_wrap(~ lineage, nrow = 1) +
  labs(x = "Day", y = "Repeatedly specific genes captured", title = "Single-time-point capture", tag = "c") +
  theme_nature()

nv <- read.csv(file.path(CROSS_DATA, "15K", "15K_naive_baseline_summary.csv"), stringsAsFactors = FALSE) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]), time = factor(time, levels = TPS)) %>%
  select(lineage, time, `Added (4-d baseline only)` = n_naive_only, `Missed (time-matched only)` = n_own_only) %>%
  pivot_longer(-c(lineage, time), names_to = "class", values_to = "n")
p4d <- ggplot(nv, aes(time, n, fill = class)) +
  geom_col(position = position_dodge(0.76), width = 0.66) +
  facet_wrap(~ lineage, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(`Added (4-d baseline only)` = NAT_PAL$direction[["up"]],
                               `Missed (time-matched only)` = NAT_PAL$direction[["down"]])) +
  scale_x_discrete(labels = c("7", "14", "21")) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Day", y = "Discordant DEGs", fill = NULL, title = "Day-4 vs time-matched baseline", tag = "d") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left") +
  guides(fill = guide_legend(nrow = 1))

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; SYM <- J$SYM
ens_of <- function(s) names(SYM)[match(s, SYM)]
tpm_plot <- function(genes) {
  e <- ens_of(genes); ok <- !is.na(e) & e %in% rownames(tpm)
  df <- bind_rows(lapply(which(ok), function(i) data.frame(
    symbol = genes[i], lineage = as.character(cd$Lineage), treatment = as.character(cd$Treatment),
    time = as.character(cd$Time), tpm = as.numeric(tpm[e[i], ]), stringsAsFactors = FALSE))) %>%
    group_by(symbol, lineage, treatment, time) %>%
    summarise(m = mean(tpm), se = sd(tpm) / sqrt(n()), .groups = "drop") %>%
    mutate(time = factor(time, levels = TPS), symbol = factor(symbol, levels = genes),
           lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
           treatment = factor(treatment, levels = c("Induced", "Control")))
  ggplot(df, aes(time, m, colour = lineage, linetype = treatment, group = interaction(lineage, treatment))) +
    geom_line(linewidth = 0.6) + geom_point(size = 1.3) +
    geom_errorbar(aes(ymin = pmax(m - se, 0), ymax = m + se), width = 0.12, linewidth = 0.28, linetype = "solid") +
    facet_wrap(~ symbol, scales = "free_y", nrow = 1) +
    scale_colour_manual(values = NAT_PAL$lineage, name = NULL) +
    scale_linetype_manual(values = c(Induced = "solid", Control = "dashed"), name = NULL) +
    scale_x_discrete(labels = c("4", "7", "14", "21")) +
    labs(x = "Day", y = "TPM (mean \u00b1 SE)", title = "Cross-lineage induction of canonical markers", tag = "e") +
    theme_nature() +
    theme(legend.position = "top", legend.justification = "left",
          strip.text = element_text(face = "bold.italic")) +
    guides(colour = guide_legend(nrow = 1, order = 1),
           linetype = guide_legend(nrow = 1, order = 2, keywidth = grid::unit(9, "mm"),
                                   override.aes = list(colour = "grey25", linewidth = 0.5)))
}
p4e <- tpm_plot(c("PPARG", "DLX5"))

row1 <- (p4a | p4b) + plot_layout(widths = c(1.22, 1.00))
row2 <- (p4c | p4d) + plot_layout(widths = c(1.00, 1.22))
fig4 <- (row1 / row2 / p4e) + plot_layout(heights = c(1.12, 0.94, 0.94))

for (nm in c("a", "b", "c", "d", "e")) {
  save_nature_fig(get(paste0("p4", nm)), paste0("Fig4", nm), FIG_SUB,
                  width_mm = if (nm == "e") NAT_WIDTH_MM else 100, height_mm = 64)
}
save_nature_fig(fig4, "Fig4_convergence", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 188)
log_step("FIG4", "Figure 4 saved")
