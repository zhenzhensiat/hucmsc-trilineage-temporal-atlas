# Generate Figure 3: temporal layers, gene turnover, reproducibility, and persistent/late programmes.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))
source(file.path(REPO_DIR, "R", "nature_style.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count
FIG_SUB <- "main_figures"
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")
LIN_LAB <- c(Adi = "Adipogenic", Ost = "Osteogenic", Cho = "Chondrogenic")
LAYERS <- c("persistent or recurrent", "late (14-21 d)", "attenuated", "confirmed transient", "reversed")

lc <- read.csv(file.path(CROSS_DATA, "15K2", "15K2_layer_counts.csv"), stringsAsFactors = FALSE) %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = rev(LIN_LAB[LINS])),
         layer = factor(layer, levels = LAYERS))
p3a <- ggplot(lc, aes(lineage, n, fill = layer)) +
  geom_col(width = 0.62, position = "fill") +
  coord_flip() +
  scale_fill_manual(values = NAT_PAL$layers, name = NULL) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.01))) +
  labs(x = NULL, y = "Fraction of lineage-specific genes", title = "Temporal layers of lineage-specific genes", tag = "a") +
  theme_nature(grid_y = FALSE) +
  theme(panel.grid.major.x = element_line(colour = NAT_PAL$grid, linewidth = 0.25),
        legend.position = "top", legend.justification = "left") +
  guides(fill = guide_legend(nrow = 1))

tv <- read.csv(file.path(CROSS_DATA, "15K", "15K_new_retained_lost.csv"), stringsAsFactors = FALSE) %>%
  filter(time != "4d") %>%
  mutate(lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]), time = factor(time, levels = TPS)) %>%
  select(lineage, time, `New or returning` = n_new_or_returning, `Retained` = n_retained, `Lost` = n_lost) %>%
  pivot_longer(-c(lineage, time), names_to = "class", values_to = "n") %>%
  mutate(class = factor(class, levels = c("Lost", "New or returning", "Retained")))
p3b <- ggplot(tv, aes(time, n, fill = class)) +
  geom_col(width = 0.62) +
  facet_wrap(~ lineage, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(`New or returning` = NAT_PAL$direction[["up"]],
                               Retained = NAT_PAL$direction[["neutral"]],
                               Lost = NAT_PAL$direction[["down"]]), name = NULL) +
  scale_x_discrete(labels = c("7", "14", "21")) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Day", y = "Genes", title = "Gene turnover between consecutive time points", tag = "b") +
  theme_nature() +
  theme(legend.position = "top", legend.justification = "left")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
lr_active <- J$lr_long %>% filter(LR_did) %>% select(lineage, ensembl_id, time) %>%
  mutate(lineage = as.character(lineage), time = as.character(time))
mf <- read.csv(gzfile(file.path(CROSS_DATA, "15M", "15M_per_timepoint_selection_freq.csv.gz")), stringsAsFactors = FALSE)
ly <- read.csv(file.path(CROSS_DATA, "15K2", "15K2_gene_layers.csv"), stringsAsFactors = FALSE) %>%
  select(lineage, ensembl_id, layer)
sf_raw <- lr_active %>%
  left_join(mf %>% select(lineage, ensembl_id, time, selection_freq_tp), by = c("lineage", "ensembl_id", "time")) %>%
  left_join(ly, by = c("lineage", "ensembl_id")) %>%
  filter(!is.na(layer))
na_audit <- sf_raw %>% group_by(lineage, time) %>%
  summarise(n_active = n(), n_na = sum(is.na(selection_freq_tp)), .groups = "drop")
log_step("FIG3", paste("Active LR not selected in limma-voom subsamples (filled as 0):",
                       paste(sprintf("%s-%s:%d/%d", na_audit$lineage, na_audit$time, na_audit$n_na, na_audit$n_active), collapse = ", ")))

sf_sum <- sf_raw %>%
  mutate(selection_freq_tp = ifelse(is.na(selection_freq_tp), 0, selection_freq_tp),
         lineage = factor(LIN_LAB[lineage], levels = LIN_LAB[LINS]),
         layer = factor(layer, levels = LAYERS)) %>%
  group_by(lineage, layer) %>%
  summarise(med = median(selection_freq_tp),
            q25 = quantile(selection_freq_tp, 0.25),
            q75 = quantile(selection_freq_tp, 0.75),
            n_obs = n(), .groups = "drop")

p3c <- ggplot(sf_sum, aes(layer, med, colour = layer)) +
  geom_linerange(aes(ymin = q25, ymax = q75), linewidth = 1.3, alpha = 0.45) +
  geom_point(size = 2.4) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_colour_manual(values = NAT_PAL$layers, guide = "none") +
  scale_x_discrete(labels = c("Persist.", "Late", "Atten.", "Trans.", "Rev.")) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0), limits = c(0, 1.04)) +
  labs(x = NULL, y = "Reselection freq. (median, IQR)",
       title = "Replicate-subsample reproducibility at active time points", tag = "c") +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 6.0))

go_raw <- read.csv(file.path(CROSS_DATA, "15R", "15R_GO_top_terms.csv"), stringsAsFactors = FALSE) %>%
  filter(grepl("persistent|late", set)) %>%
  separate(set, into = c("lin", "layer", "dir"), sep = "_", extra = "merge") %>%
  mutate(Count = as.integer(sub("/.*", "", GeneRatio)))

curated_terms <- c(
  "Adi|persistent|Up"   = "response to fatty acid",
  "Adi|persistent|Down" = "antiviral innate immune response",
  "Adi|late|Up"         = "proton transmembrane transport",
  "Ost|persistent|Down" = "hyaluronan biosynthetic process",
  "Ost|late|Down"       = "chemotaxis",
  "Cho|persistent|Down" = "nuclear division",
  "Cho|late|Up"         = "extracellular matrix organization",
  "Cho|late|Down"       = "negative regulation of apoptotic signaling pathway"
)
go_raw$key <- paste(go_raw$lin, go_raw$layer, go_raw$dir, sep = "|")
go <- bind_rows(lapply(names(curated_terms), function(k) {
  sub <- go_raw %>% filter(key == k)
  if (!nrow(sub)) return(NULL)
  hit <- sub %>% filter(Description == curated_terms[[k]])
  if (nrow(hit)) hit[1, , drop = FALSE] else sub %>% slice_min(p.adjust, n = 1, with_ties = FALSE)
})) %>%
  mutate(lineage = factor(lin, levels = LINS),
         layer_lab = ifelse(layer == "persistent", "Persistent", "Late"),
         neglog = -log10(p.adjust),
         term_lab = paste0(stringr::str_wrap(Description, 28), " (", dir, ")"))

p3d1 <- ggplot(go, aes(lineage, reorder(term_lab, neglog), size = Count, colour = neglog)) +
  geom_point() +
  facet_wrap(~ layer_lab, nrow = 1) +
  scale_x_discrete(labels = c("Adi", "Ost", "Cho")) +
  scale_colour_gradient(low = NAT_PAL$go_low, high = NAT_PAL$go_high, name = "-log10 padj",
                        guide = guide_colourbar(barwidth = unit(5, "pt"), barheight = unit(26, "pt"))) +
  scale_size_continuous(name = "Genes", range = c(1.8, 4.2)) +
  labs(x = NULL, y = NULL, title = "GO: persistent & late programmes", tag = "d") +
  theme_nature(grid_y = TRUE) +
  theme(axis.text.y = element_text(size = 6.0, lineheight = 0.90),
        axis.text.x = element_text(size = 6.0),
        legend.position = "right", legend.box = "vertical")

genes <- list(Adi = c("GREM2", "SFRP2", "LBP", "SCARA5"),
              Ost = c("ATP1A2", "TIMP3", "C4A", "PARM1"),
              Cho = c("COL11A1", "IGF1", "TNC", "BGN"))
gene_df <- bind_rows(lapply(names(genes), function(L) {
  data.frame(lineage = L, symbol = genes[[L]], stringsAsFactors = FALSE)
}))
hm <- J$lr_long %>%
  inner_join(gene_df, by = c("lineage", "symbol")) %>%
  group_by(lineage, symbol, time) %>%
  slice_max(abs(did_min), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(did_cap = pmin(pmax(did_min, -1.5), 6.0),
         lineage = factor(lineage, levels = LINS),
         time = factor(time, levels = TPS),
         symbol = factor(symbol, levels = rev(unlist(genes))))

p3d2 <- ggplot(hm, aes(time, symbol, fill = did_cap)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_point(data = filter(hm, LR_did), size = 1.0, colour = "white") +
  facet_grid(lineage ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = NAT_PAL$hm_low, mid = NAT_PAL$hm_mid, high = NAT_PAL$cal_hi, midpoint = 0,
                       limits = c(-1.5, 6.0), name = "Min. DiD\n(log2)",
                       guide = guide_colourbar(barwidth = unit(5, "pt"), barheight = unit(28, "pt"))) +
  scale_x_discrete(labels = c("4", "7", "14", "21"), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Day", y = NULL, title = "Cross-lineage specificity (dots: active)") +
  theme_nature_heatmap() +
  theme(axis.text.y = element_text(size = 6.0, face = "italic"),
        strip.text.y = element_text(angle = 0))

row4 <- (p3d1 | p3d2) + plot_layout(widths = c(1.32, 1.00))
fig3 <- (p3a / p3b / p3c / row4) +
  plot_layout(heights = c(0.62, 0.86, 0.80, 1.48))

for (nm in c("a", "b", "c")) {
  save_nature_fig(get(paste0("p3", nm)), paste0("Fig3", nm), FIG_SUB,
                  width_mm = NAT_WIDTH_MM, height_mm = if (nm == "a") 45 else 58)
}
save_nature_fig(row4, "Fig3d_go_rep", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 76)
save_nature_fig(fig3, "Fig3_transient_layers", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 190)
log_step("FIG3", "Figure 3 saved")
