# Generate Figure 2: asynchronous onset, event timing, early-window GO, and TF activities.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))
source(file.path(REPO_DIR, "R", "nature_style.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count
FIG_SUB <- "main_figures"
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")
LIN_LAB <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")

on <- read.csv(file.path(CROSS_DATA, "15K", "15K_onset_counts.csv"), stringsAsFactors = FALSE) %>%
  group_by(lineage, onset) %>% summarise(n = sum(n), .groups = "drop") %>%
  complete(lineage = LINS, onset = TPS, fill = list(n = 0)) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]), onset = factor(onset, levels = TPS))
cu <- read.csv(file.path(CROSS_DATA, "15K", "15K_cumulative_LR.csv"), stringsAsFactors = FALSE) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]), time = factor(time, levels = TPS))

p2a1 <- ggplot(on, aes(onset, n, fill = lineage)) +
  geom_col(width = 0.64, show.legend = FALSE) +
  geom_text(aes(label = scales::comma(n)), vjust = -0.35, size = 2.15, colour = NAT_PAL$ink) +
  facet_wrap(~ lineage, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = NAT_PAL$lineage) +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.20))) +
  labs(x = NULL, y = "New specific genes", title = "Onset of lineage specificity", tag = "a") +
  theme_nature() +
  theme(plot.margin = margin(2.5, 4.5, 1, 3.5, "pt"))

p2a2 <- ggplot(cu, aes(time, cumulative, colour = lineage, group = lineage)) +
  geom_line(linewidth = 0.65) + geom_point(size = 1.45) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_colour_manual(values = NAT_PAL$lineage, guide = "none") +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Day", y = "Cumulative genes", title = "Cumulative lineage-specific genes") +
  theme_nature() +
  theme(strip.background = element_blank(), strip.text = element_blank(),
        plot.margin = margin(1, 4.5, 2.5, 3.5, "pt"))

ic <- read.csv(file.path(CROSS_DATA, "15K", "15K_induction_control_timing.csv"), stringsAsFactors = FALSE) %>%
  filter(lfc > 1) %>%
  group_by(lineage, symbol) %>% slice_min(match(time, TPS), n = 1, with_ties = FALSE) %>% ungroup() %>%
  count(lineage, time, name = "n") %>% mutate(class = "Induction control")
lr <- read.csv(file.path(CROSS_DATA, "15K", "15K_onset_by_gene.csv"), stringsAsFactors = FALSE) %>%
  count(lineage, onset, name = "n") %>% rename(time = onset) %>% mutate(class = "Lineage-specific")
cn <- read.csv(file.path(CROSS_DATA, "15L", "15L_canonical_onset.csv"), stringsAsFactors = FALSE) %>%
  filter(!is.na(first_own)) %>% count(target, first_own) %>%
  rename(lineage = target, time = first_own) %>% mutate(class = "Canonical marker")
ev <- bind_rows(ic, lr, cn) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]), time = factor(time, levels = TPS),
         class = factor(class, levels = c("Induction control", "Lineage-specific", "Canonical marker")),
         log_n = log10(n + 1))

ev_cols <- c("Induction control" = NAT_PAL$events[["Induction control"]],
             "Lineage-specific"  = NAT_PAL$events[["Lineage-resolving"]],
             "Canonical marker"  = NAT_PAL$events[["Canonical marker"]])

p2b <- ggplot(ev, aes(time, class, size = log_n, colour = class)) +
  geom_point(alpha = 0.92) +
  geom_text(aes(label = scales::comma(n)), vjust = -1.25, size = 2.15, colour = NAT_PAL$ink, show.legend = FALSE) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_size_continuous(name = "Genes", range = c(1.6, 5.0),
                        breaks = log10(c(5, 50, 500, 2500) + 1),
                        labels = c("5", "50", "500", "2,500")) +
  scale_colour_manual(values = ev_cols, guide = "none") +
  scale_x_discrete(labels = c("4", "7", "14", "21")) +
  scale_y_discrete(expand = expansion(add = c(0.55, 0.80))) +
  labs(x = "Day", y = NULL, title = "Timing of first induction or lineage specificity", tag = "b") +
  theme_nature()

cho_raw <- read.csv(file.path(CROSS_DATA, "15N", "15N_cho4d_GO.csv"), stringsAsFactors = FALSE)
cho <- dedup_go_by_jaccard(cho_raw, max_n = 4, max_jacc = 0.50) %>%
  mutate(window = "Cho 4 d\n(early)", term = Description, padj = p.adjust, n = Count)
ost_raw <- read.csv(file.path(CROSS_DATA, "15K", "15K_ost7d_transient_GO.csv"), stringsAsFactors = FALSE) %>%
  filter(direction == "Up")
ost <- dedup_go_by_jaccard(ost_raw, max_n = 4, max_jacc = 0.50) %>%
  mutate(window = "Ost 7 d\n(transient)", term = Description, padj = p.adjust, n = Count)
go <- bind_rows(cho, ost) %>% mutate(neglog = -log10(padj), term = stringr::str_wrap(term, 30))

p2c1 <- ggplot(go, aes(window, reorder(term, neglog), size = n, colour = neglog)) +
  geom_point() +
  scale_colour_gradient(low = NAT_PAL$go_low, high = NAT_PAL$go_high, name = "-log10 padj",
                        guide = guide_colourbar(barwidth = unit(5, "pt"), barheight = unit(26, "pt"))) +
  scale_size_continuous(name = "Genes", range = c(1.8, 4.2)) +
  labs(x = NULL, y = NULL, title = "Early transient-window GO", tag = "c") +
  theme_nature(grid_y = TRUE) +
  theme(axis.text.y = element_text(size = 6.0, lineheight = 0.90),
        legend.position = "right", legend.box = "vertical")

tf <- read.csv(file.path(CROSS_DATA, "15Q", "15Q_tf_activity.csv"), stringsAsFactors = FALSE)
top_tf_tbl <- tf %>%
  group_by(lineage, source) %>%
  summarise(max_abs = max(abs(score), na.rm = TRUE), .groups = "drop") %>%
  group_by(lineage) %>%
  slice_max(max_abs, n = 4, with_ties = FALSE) %>%
  ungroup()
tf_ord <- tf %>%
  filter(source %in% unique(top_tf_tbl$source)) %>%
  group_by(source) %>%
  slice_max(abs(score), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(lin_rank = match(lineage, LINS), tp_rank = match(time, TPS)) %>%
  arrange(lin_rank, tp_rank, desc(abs(score))) %>%
  pull(source)
log_step("FIG2", sprintf("Top TFs (4/lineage rule): %s", paste(tf_ord, collapse = ", ")))

tf_plot <- tf %>%
  filter(source %in% tf_ord) %>%
  mutate(time = factor(time, levels = TPS),
         source = factor(source, levels = rev(tf_ord)),
         lineage = factor(lineage, levels = LINS))
p2c2 <- ggplot(tf_plot, aes(time, source, fill = score)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_fill_gradient2(low = NAT_PAL$hm_low, mid = NAT_PAL$hm_mid, high = NAT_PAL$hm_high, midpoint = 0,
                       name = "TF activity",
                       guide = guide_colourbar(barwidth = unit(5, "pt"), barheight = unit(30, "pt"))) +
  scale_x_discrete(labels = c("4", "7", "14", "21"), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Day", y = NULL, title = "Top inferred TF activities (DiD)") +
  theme_nature_heatmap() +
  theme(axis.text.y = element_text(size = 6.0),
        axis.text.x = element_text(size = 6.0),
        panel.spacing = unit(3.5, "pt"))

row3 <- (p2c1 | p2c2) + plot_layout(widths = c(1.02, 1.32))
fig2 <- (p2a1 / p2a2 / p2b / row3) +
  plot_layout(heights = c(0.86, 0.72, 0.94, 1.30))

for (nm in c("a1", "a2", "b", "c1", "c2")) {
  save_nature_fig(get(paste0("p2", nm)), paste0("Fig2", nm), FIG_SUB, width_mm = 135, height_mm = 60)
}
save_nature_fig(fig2, "Fig2_async_onset", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 188)
log_step("FIG2", "Figure 2 saved")
