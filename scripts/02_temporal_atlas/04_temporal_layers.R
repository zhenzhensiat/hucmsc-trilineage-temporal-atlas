# Assign lineage-resolving genes into five temporal layers using signed DiD and direction consistency.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count

STEP <- "15K2"; FIG_SUB <- "15K2_Transient"
OUT <- file.path(CROSS_DATA, "15K2"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")
LIN_COL <- c(Adi = "#E64B35", Ost = "#4DBBD5", Cho = "#00A087")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
lr <- J$lr_long
lr$time <- factor(as.character(lr$time), levels = TPS)
lr$lineage <- factor(as.character(lr$lineage), levels = LINS)
lr$tp <- as.integer(lr$time)

onset <- read.csv(file.path(CROSS_DATA, "15K", "15K_onset_by_gene.csv"), stringsAsFactors = FALSE)
onset$lineage <- factor(onset$lineage, levels = LINS)
onset$dir_sign <- ifelse(onset$direction == "Up", 1, -1)
if (!"dir_consistent" %in% names(onset)) {

  dc <- lr %>% filter(LR_did) %>% group_by(lineage, ensembl_id) %>%
    summarise(dir_consistent = dplyr::n_distinct(direction) == 1L, .groups = "drop")
  onset <- onset %>% left_join(dc, by = c("lineage", "ensembl_id"))
}

later <- lr %>% inner_join(onset %>% select(lineage, ensembl_id, last_tp, dir_sign),
                           by = c("lineage", "ensembl_id")) %>%
  filter(tp > last_tp) %>%
  group_by(lineage, ensembl_id) %>%
  summarise(
    any_reversed  = any(sign(own_lfc) != dir_sign & abs(own_lfc) >= 0.5 & did_min >= 0.5, na.rm = TRUE),
    any_recurrent = any(sign(own_lfc) == dir_sign & abs(own_lfc) >= 1.0 & did_min >= 1.0, na.rm = TRUE),
    any_weak_same = any(sign(own_lfc) == dir_sign & (abs(own_lfc) >= 0.5 | did_min >= 0.5), na.rm = TRUE),
    max_abs_own_later = max(abs(own_lfc), na.rm = TRUE),
    max_did_later     = max(did_min, na.rm = TRUE),
    .groups = "drop")

cls <- onset %>% left_join(later, by = c("lineage", "ensembl_id")) %>%
  mutate(
    layer = case_when(
      stratum == "late (14-21 d)" & (dir_consistent %in% TRUE) ~ "late (14-21 d)",
      !(dir_consistent %in% TRUE) ~ "reversed",
      stratum == "early, persistent" ~ "persistent or recurrent",
      any_recurrent %in% TRUE ~ "persistent or recurrent",
      any_reversed %in% TRUE ~ "reversed",
      any_weak_same %in% TRUE ~ "attenuated",
      TRUE ~ "confirmed transient"))
write.csv(cls, file.path(OUT, "15K2_gene_layers.csv"), row.names = FALSE)

cnt <- cls %>% group_by(lineage, layer) %>% summarise(n = n(), .groups = "drop") %>%
  group_by(lineage) %>% mutate(frac = n / sum(n)) %>% ungroup()
write.csv(cnt, file.path(OUT, "15K2_layer_counts.csv"), row.names = FALSE)

trans <- cls %>% filter(stratum == "early, transient")
trans_cnt <- trans %>% group_by(lineage, layer) %>% summarise(n = n(), .groups = "drop") %>%
  group_by(lineage) %>% mutate(frac = n / sum(n)) %>% ungroup()
write.csv(trans_cnt, file.path(OUT, "15K2_transient_subclasses.csv"), row.names = FALSE)

p <- ggplot(cnt, aes(factor(lineage, levels = LINS), n, fill = layer)) +
  geom_col(width = 0.65) + coord_flip() +
  scale_fill_manual(values = c(`persistent or recurrent` = "#3C5488",
                               `confirmed transient` = "#E64B35",
                               `attenuated` = "#F39B7F",
                               `reversed` = "#91D1C2",
                               `late (14-21 d)` = "#00A087")) +
  labs(x = NULL, y = "Lineage-resolving genes", fill = NULL) + theme15 +
  theme(legend.position = "top")
save_cross_fig(p, "15K2_layers", FIG_SUB, width = 7.2, height = 3.4)

sink(file.path(OUT, "15K2_SUMMARY.txt"))
cat("Temporal layer classification summary\n\n")
cat("All lineage-resolving genes by layer:\n"); print(as.data.frame(cnt), row.names = FALSE)
cat("\nPersistent or recurrent breakdown by direction:\n")
print(as.data.frame(cls %>% filter(layer == "persistent or recurrent") %>% count(lineage, direction)), row.names = FALSE)
cat("\nEarly-transient genes only:\n"); print(as.data.frame(trans_cnt), row.names = FALSE)
sink()
log_step(STEP, "Temporal layer classification completed")
