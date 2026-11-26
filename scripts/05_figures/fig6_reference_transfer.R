# Generate Figure 6 (LOTO reference shifts, external transfer) and supplementary GSE37521 panel.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))
source(file.path(REPO_DIR, "R", "nature_style.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count
FIG_SUB <- "main_figures"
SUP_SUB <- "supplementary_figures"
TPS <- c("4d", "7d", "14d", "21d")

lo <- read.csv(file.path(CROSS_DATA, "15B2", "15B2_LOTO_reference_bias.csv"), stringsAsFactors = FALSE) %>%
  filter(frame == "TPM", (grepl("^Lineage", scope) & ctype == "own") | (grepl("^Pair", scope) & ctype == "dir")) %>%
  mutate(scope = factor(scope, levels = c("Lineage_Adi", "Lineage_Ost", "Lineage_Cho", "Pair_AdiOst", "Pair_AdiCho", "Pair_OstCho"),
                        labels = c("Adi induced vs control", "Ost induced vs control", "Cho induced vs control",
                                   "Adi vs Ost", "Adi vs Cho", "Ost vs Cho")),
         heldout = factor(heldout, levels = TPS))
lo_long <- lo %>% transmute(scope, heldout, `Reselected references` = abs(bias_loto_refs), GAPDH = abs(bias_GAPDH)) %>%
  pivot_longer(c(`Reselected references`, GAPDH), names_to = "normaliser", values_to = "shift") %>%
  mutate(normaliser = factor(normaliser, levels = c("GAPDH", "Reselected references")))
p6a <- ggplot(lo_long, aes(heldout, shift, fill = normaliser)) +
  geom_col(position = position_dodge(0.78), width = 0.68) +
  facet_wrap(~ scope, nrow = 2) +
  scale_fill_manual(values = c(GAPDH = NAT_PAL$method[["conventional"]],
                               `Reselected references` = NAT_PAL$method[["framework"]])) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Held-out day", y = "|Normalisation shift| (log2)", fill = NULL,
       title = "Reference reselection (LOTO)", tag = "a") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")

dd <- read.csv(file.path(CROSS_DATA, "15D", "15D2_GSE80614_DiD_concordance.csv"), stringsAsFactors = FALSE) %>%
  mutate(our_time = factor(our_time, levels = TPS),
         bar_lab = paste0(round(sign_agreement * 100), "%\n(n=", scales::comma(n_genes), ")"))
p6b <- ggplot(dd, aes(our_time, sign_agreement)) +
  geom_col(fill = NAT_PAL$direction[["down"]], width = 0.58) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = NAT_PAL$go_high, linewidth = 0.4) +
  geom_text(aes(label = bar_lab), vjust = -0.25, size = 2.15, lineheight = 0.90, colour = NAT_PAL$ink) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 0.86), expand = expansion(mult = c(0, 0.04))) +
  labs(x = "hUC-MSC day", y = "Sign agreement with GSE80614",
       title = "Adi-Ost DiD direction transfer", tag = "b") +
  theme_nature()

g80_raw <- read.csv(file.path(CROSS_DATA, "15D", "15D2_GSE80614_identity_AUC.csv"), stringsAsFactors = FALSE) %>%
  filter(panel %in% c("ScoreCard", "Canonical"))
g80 <- bind_rows(
  g80_raw %>% transmute(panel, lineage = "Adi", AUC = AUC_AdiModule, n_lab = as.character(n_Adi_genes)),
  g80_raw %>% transmute(panel, lineage = "Ost", AUC = AUC_OstModule, n_lab = as.character(n_Ost_genes))
) %>% mutate(dataset = "GSE80614\nBM-MSC, 72-96 h")

gml_all <- read.csv(file.path(CROSS_DATA, "15G", "15G_external_identity_AUC.csv"), stringsAsFactors = FALSE) %>%
  transmute(panel, lineage, AUC = AUC_vs_other_lineages,
            dataset = recode(dataset, GSE204847 = "GSE204847\nadipose progenitors, d3",
                             GSE37521_ML = "GSE37521\nadipose MSC, d3-7"),
            n_lab = as.character(n_genes))

ext_main <- bind_rows(g80, filter(gml_all, grepl("^GSE204847", dataset))) %>%
  mutate(panel = factor(recode(panel, ScoreCard = "Composite panel", Canonical = "Canonical panel"),
                        levels = c("Canonical panel", "Composite panel")),
         lineage = factor(lineage, levels = c("Adi", "Ost", "Cho")),
         dataset = factor(dataset, levels = c("GSE80614\nBM-MSC, 72-96 h",
                                              "GSE204847\nadipose progenitors, d3")))

p6c <- ggplot(ext_main, aes(lineage, AUC, fill = panel)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_col(position = position_dodge(0.78), width = 0.66) +
  geom_text(aes(label = n_lab, y = AUC + 0.045), position = position_dodge(0.78), size = 2.15, colour = NAT_PAL$ink) +
  facet_wrap(~ dataset, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = c(`Canonical panel` = NAT_PAL$method[["conventional"]],
                               `Composite panel` = NAT_PAL$method[["framework"]])) +
  scale_y_continuous(breaks = c(0, 0.3, 0.6, 0.9), expand = expansion(mult = c(0, 0.04))) +
  coord_cartesian(ylim = c(0, 1.14)) +
  labs(x = "Lineage module", y = "AUC vs other lineage(s)", fill = NULL,
       title = "External module transfer (two- and three-lineage cohorts)", tag = "c") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left",
        strip.text = element_text(size = 6.0, lineheight = 0.92))

row2 <- (p6b | p6c) + plot_layout(widths = c(1.05, 1.50))
fig6 <- (p6a / row2) + plot_layout(heights = c(1.22, 1.00))

save_nature_fig(fig6, "Fig6_reference_transfer", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 148)
for (nm in c("a", "b", "c")) {
  save_nature_fig(get(paste0("p6", nm)), paste0("Fig6", nm), FIG_SUB,
                  width_mm = if (nm == "a") NAT_WIDTH_MM else 100,
                  height_mm = if (nm == "a") 80 else 64)
}

ext_sup <- gml_all %>%
  filter(grepl("^GSE37521", dataset)) %>%
  mutate(panel = factor(recode(panel, ScoreCard = "Composite panel", Canonical = "Canonical panel"),
                        levels = c("Canonical panel", "Composite panel")),
         lineage = factor(lineage, levels = c("Adi", "Ost", "Cho")))
ps11 <- ggplot(ext_sup, aes(lineage, AUC, fill = panel)) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "#8C96A0", linewidth = 0.35) +
  geom_col(position = position_dodge(0.76), width = 0.64) +
  geom_text(aes(label = paste0("n=", n_lab), y = AUC + 0.045), position = position_dodge(0.76), size = 2.15, colour = NAT_PAL$ink) +
  scale_fill_manual(values = c(`Canonical panel` = NAT_PAL$method[["conventional"]],
                               `Composite panel` = NAT_PAL$method[["framework"]])) +
  scale_y_continuous(breaks = c(0, 0.3, 0.6, 0.9), expand = expansion(mult = c(0, 0.04))) +
  coord_cartesian(ylim = c(0, 1.14)) +
  labs(x = "Lineage module", y = "AUC vs other lineages", fill = NULL,
       title = "External transfer in sparse tag-based profiles (GSE37521, adipose MSCs, d3-7)") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")
save_nature_fig(ps11, "FigS12_gse37521_transfer", SUP_SUB, width_mm = 110, height_mm = 68)
log_step("FIG6", "Figure 6 and FigS12 saved")
