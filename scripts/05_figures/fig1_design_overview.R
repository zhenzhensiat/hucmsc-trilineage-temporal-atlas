# Generate Figure 1 (design, DEGs, drift, shared core) and supplementary METI-FS summary.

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

p1a <- ggplot() +
  xlim(0, 24.5) + ylim(0.15, 4.15) +
  annotate("rect", xmin = 0.15, xmax = 3.15, ymin = 1.15, ymax = 3.25, fill = "#F4F6F8", colour = "#8C96A0", linewidth = 0.35) +
  annotate("text", x = 1.65, y = 2.20, label = "hUC-MSCs\nPassage 4\n84 libraries", size = 2.25, fontface = "bold", colour = NAT_PAL$ink, lineheight = 1.05) +
  annotate("rect", xmin = 3.85, xmax = 9.95, ymin = 2.95, ymax = 3.85, fill = "#FBECE8", colour = NAT_PAL$lineage_short[["Adi"]], linewidth = 0.45) +
  annotate("text", x = 4.08, y = 3.40, label = "Adipogenic (monolayer)\nDex 1 \u00b5M, IBMX, Ins, Indo", size = 2.15, hjust = 0, colour = NAT_PAL$ink, lineheight = 0.98) +
  annotate("rect", xmin = 3.85, xmax = 9.95, ymin = 1.75, ymax = 2.65, fill = "#EBF3F9", colour = NAT_PAL$lineage_short[["Ost"]], linewidth = 0.45) +
  annotate("text", x = 4.08, y = 2.20, label = "Osteogenic (monolayer)\nDex 100 nM, Asc, \u03b2-GP", size = 2.15, hjust = 0, colour = NAT_PAL$ink, lineheight = 0.98) +
  annotate("rect", xmin = 3.85, xmax = 9.95, ymin = 0.55, ymax = 1.45, fill = "#E9F5F2", colour = NAT_PAL$lineage_short[["Cho"]], linewidth = 0.45) +
  annotate("text", x = 4.08, y = 1.00, label = "Chondrogenic (3D pellet)\nTGF-\u03b23, Dex 100 nM, Asc, ITS", size = 2.15, hjust = 0, colour = NAT_PAL$ink, lineheight = 0.98) +
  annotate("text", x = 6.90, y = 0.28, label = "Shared media components: Dex (all 3), Asc (Ost + Cho)", size = 2.15, fontface = "italic", colour = NAT_PAL$sub_ink) +
  annotate("segment", x = 3.15, xend = 3.80, y = 2.55, yend = 3.40, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("segment", x = 3.15, xend = 3.80, y = 2.20, yend = 2.20, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("segment", x = 3.15, xend = 3.80, y = 1.85, yend = 1.00, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("rect", xmin = 10.60, xmax = 14.30, ymin = 0.55, ymax = 3.85, fill = "#F8F9FA", colour = "#8C96A0", linewidth = 0.35) +
  annotate("text", x = 12.45, y = 3.45, label = "Time points", size = 2.2, fontface = "bold", colour = NAT_PAL$ink) +
  annotate("text", x = 12.45, y = 2.55, label = "4, 7, 14, 21 d", size = 2.2, colour = NAT_PAL$ink) +
  annotate("text", x = 12.45, y = 1.50, label = "4 induced +\n3 same-day ctl\nper lineage & day", size = 2.15, colour = NAT_PAL$sub_ink, lineheight = 1.02) +
  annotate("segment", x = 9.95, xend = 10.55, y = 3.40, yend = 3.40, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("segment", x = 9.95, xend = 10.55, y = 2.20, yend = 2.20, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("segment", x = 9.95, xend = 10.55, y = 1.00, yend = 1.00, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("rect", xmin = 15.10, xmax = 19.65, ymin = 3.00, ymax = 3.85, fill = NAT_PAL$budget[["drift"]], colour = NA) +
  annotate("text", x = 17.38, y = 3.42, label = "Culture-time drift\n(ctl vs 4 d ctl)", size = 2.15, colour = NAT_PAL$ink, lineheight = 0.96) +
  annotate("rect", xmin = 15.10, xmax = 19.65, ymin = 1.78, ymax = 2.63, fill = NAT_PAL$budget[["shared"]], colour = NA) +
  annotate("text", x = 17.38, y = 2.20, label = "Shared response\n(3-lineage mean)", size = 2.15, colour = NAT_PAL$ink, lineheight = 0.96) +
  annotate("rect", xmin = 15.10, xmax = 19.65, ymin = 0.55, ymax = 1.40, fill = NAT_PAL$budget[["specific"]], colour = NA) +
  annotate("text", x = 17.38, y = 0.98, label = "Lineage-specific\n(joint DiD)", size = 2.15, colour = "white", lineheight = 0.96) +
  annotate("segment", x = 14.30, xend = 15.05, y = 2.20, yend = 3.42, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("segment", x = 14.30, xend = 15.05, y = 2.20, yend = 2.20, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("segment", x = 14.30, xend = 15.05, y = 2.20, yend = 0.98, arrow = arrow(length = unit(1.2, "mm"), type = "closed"), colour = "#55606E", linewidth = 0.35) +
  annotate("rect", xmin = 20.15, xmax = 24.35, ymin = 0.55, ymax = 3.85, fill = "#F8F9FA", colour = "#CBD2D9", linewidth = 0.35) +
  annotate("text", x = 20.38, y = 2.20,
           label = "Two analyses:\n1. Within-lineage\n   response\n   (responsive sets)\n2. Cross-lineage\n   specificity\n   (temporal atlas)",
           size = 2.15, hjust = 0, colour = NAT_PAL$ink, lineheight = 1.06) +
  labs(title = "Parallel trilineage induction design and signal decomposition", tag = "a") +
  theme_void(base_size = NAT_BASE_PT, base_family = "sans") +
  theme(plot.title = element_text(size = NAT_BASE_PT + 0.5, face = "bold", colour = NAT_PAL$ink, hjust = 0, margin = margin(b = 2)),
        plot.tag = element_text(size = NAT_BASE_PT + 1.8, face = "bold", colour = "#000000"),
        plot.tag.position = c(0, 1),
        plot.margin = margin(2, 4, 2, 3, "pt"))

deg <- read.csv(file.path(CROSS_DATA, "15A", "15A_LR_counts_by_time.csv"), stringsAsFactors = FALSE) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]), time = factor(time, levels = TPS),
         direction = factor(direction, levels = c("Up", "Down")))
p1b <- ggplot(deg, aes(time, n_own_DEG, fill = direction)) +
  geom_col(width = 0.66) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_fill_manual(values = c(Up = NAT_PAL$direction[["up"]], Down = NAT_PAL$direction[["down"]]), name = NULL) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Day", y = "DEGs vs same-day controls", title = "Induced transcriptional response", tag = "b") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")

dr <- read.csv(file.path(CROSS_DATA, "15L", "15L_control_drift_summary.csv"), stringsAsFactors = FALSE) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]), time = factor(time, levels = TPS))
p1c <- ggplot(dr, aes(time, n_drift, colour = lineage, group = lineage)) +
  geom_line(linewidth = 0.65) + geom_point(size = 1.5) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_colour_manual(values = NAT_PAL$lineage, guide = "none") +
  scale_x_discrete(labels = c("7", "14", "21")) +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Day", y = "DEGs in controls vs 4 d", title = "Culture-time drift in controls", tag = "c") +
  theme_nature()

ov <- read.csv(file.path(CROSS_DATA, "12B_candidate_pool_hypergeometric.csv"), stringsAsFactors = FALSE)
pair <- data.frame(set = c("Adi-Ost", "Adi-Cho", "Ost-Cho"),
                   n = ov$k[match(c("Adi vs Ost", "Adi vs Cho", "Ost vs Cho"), ov$Comparison)])
g402 <- read.csv(file.path(CROSS_DATA, "12G_shared_402_direction.csv"), stringsAsFactors = FALSE)
dirn <- as.data.frame(table(g402$category), stringsAsFactors = FALSE); names(dirn) <- c("cat", "n")
ovl <- bind_rows(data.frame(set = pair$set, n = pair$n, cat = "Pairwise"),
                 data.frame(set = "All three", n = dirn$n, cat = dirn$cat)) %>%
  mutate(set = factor(set, levels = c("Adi-Ost", "Adi-Cho", "Ost-Cho", "All three")),
         cat = factor(cat, levels = c("All Up", "All Down", "Mixed", "Pairwise")))
p1d1 <- ggplot(ovl, aes(set, n, fill = cat)) +
  geom_col(width = 0.62) +
  scale_fill_manual(values = c("All Up" = NAT_PAL$direction[["up"]],
                               "All Down" = NAT_PAL$direction[["down"]],
                               Mixed = NAT_PAL$direction[["neutral"]],
                               Pairwise = NAT_PAL$direction[["pale"]]), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Shared responsive genes", title = "Responsive-set overlap", tag = "d") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left",
        legend.key.size = unit(6.5, "pt")) +
  guides(fill = guide_legend(nrow = 1))

core_raw <- read.csv(file.path(CROSS_DATA, "12H_shared402_GO_BP_by_direction.csv"), stringsAsFactors = FALSE)
core <- bind_rows(lapply(split(core_raw, core_raw$Direction), dedup_go_by_jaccard, max_n = 3, max_jacc = 0.50)) %>%
  mutate(neglog = -log10(p.adjust), term = stringr::str_wrap(Description, 30),
         Direction = recode(Direction, All_Up = "Core up\n(152)", All_Down = "Core down\n(192)"))
p1d2 <- ggplot(core, aes(Direction, reorder(term, neglog), size = Count, colour = neglog)) +
  geom_point() +
  scale_colour_gradient(low = NAT_PAL$go_low, high = NAT_PAL$go_high, name = "-log10 padj",
                        guide = guide_colourbar(barwidth = unit(5, "pt"), barheight = unit(26, "pt"))) +
  scale_size_continuous(name = "Genes", range = c(1.8, 4.2)) +
  labs(x = NULL, y = NULL, title = "Shared core GO (344 genes, non-redundant)") +
  theme_nature(grid_y = TRUE) +
  theme(axis.text.y = element_text(size = 6.0, lineheight = 0.92),
        legend.position = "right", legend.box = "vertical")

row2 <- (p1b | p1c) + plot_layout(widths = c(1.18, 1.00))
row3 <- (p1d1 | p1d2) + plot_layout(widths = c(0.95, 1.38))
fig1 <- (p1a / row2 / row3) + plot_layout(heights = c(1.05, 1.02, 1.08))

save_nature_fig(p1a, "Fig1a", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 58)
save_nature_fig(p1b, "Fig1b", FIG_SUB, width_mm = 100, height_mm = 58)
save_nature_fig(p1c, "Fig1c", FIG_SUB, width_mm = 90, height_mm = 58)
save_nature_fig(row3, "Fig1d_shared_core", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 62)
save_nature_fig(fig1, "Fig1_design_overview", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 186)

fun <- bind_rows(lapply(LINS, function(L) {
  f <- list.files(file.path(BASE_DIR, c(Adi = "AdipoMSC", Ost = "OstMSC", Cho = "ChoMSC")[L]),
                  pattern = "^candidate_pool.rds$", recursive = TRUE, full.names = TRUE)
  p <- readRDS(f[which.max(file.mtime(f))])
  data.frame(lineage = LIN_LAB[[L]],
             stage = factor(c("Temporal\n(maSigPro)", "Co-expression\n(WGCNA)", "Effect size\n(|LFC|>1)"),
                            levels = c("Temporal\n(maSigPro)", "Co-expression\n(WGCNA)", "Effect size\n(|LFC|>1)")),
             n = c(p$n_masigpro_interaction, p$n_pool_pre_effect, p$n_pool_post_effect))
}))
fun$lineage <- factor(fun$lineage, levels = LIN_LAB[LINS])
ps2a <- ggplot(fun, aes(stage, n, colour = lineage, group = lineage)) +
  geom_line(linewidth = 0.65) + geom_point(size = 1.6) +
  scale_y_log10(labels = scales::comma, limits = c(1000, 12000)) +
  scale_colour_manual(values = NAT_PAL$lineage, labels = c("Adi", "Ost", "Cho"), name = NULL) +
  labs(x = NULL, y = "Genes (log10)", title = "Within-lineage screening funnel", tag = "a") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left", legend.key.width = unit(10, "pt"))

kin <- bind_rows(lapply(LINS, function(L) {
  k <- read.csv(file.path(BASE_DIR, c(Adi = "AdipoMSC", Ost = "OstMSC", Cho = "ChoMSC")[L],
                          "data_cross", "Kinetic_v2_gene_classification.csv"), stringsAsFactors = FALSE)
  as.data.frame(table(k$Macro_Category)) %>% setNames(c("kinetic", "n")) %>% mutate(lineage = LIN_LAB[[L]])
}))
kin$lineage <- factor(kin$lineage, levels = LIN_LAB[LINS])
kin$kinetic <- factor(kin$kinetic,
                      levels = c("Sustained-Up", "Sustained-Down", "Early-Onset-Up",
                                 "Early-Onset-Down", "Late-Onset-Up", "Late-Onset-Down"))
ps2b <- ggplot(kin, aes(lineage, n, fill = kinetic)) +
  geom_col(width = 0.58, position = "fill") +
  scale_fill_manual(values = NAT_PAL$kinetics, name = NULL) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Fraction of dynamic genes", title = "Kinetic classes", tag = "b") +
  theme_nature() +
  theme(legend.position = "right", legend.key.size = unit(6.5, "pt"))

figs4 <- (ps2a | ps2b) + plot_layout(widths = c(1.05, 1.30))
save_nature_fig(figs4, "FigS4_metifs_screen", SUP_SUB, width_mm = NAT_WIDTH_MM, height_mm = 68)
log_step("FIG1", "Figure 1 and FigS4 saved")
