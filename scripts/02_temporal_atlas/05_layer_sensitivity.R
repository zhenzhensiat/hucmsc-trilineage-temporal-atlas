# Threshold sensitivity analysis for temporal layer classification across seven cutoffs.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15K3"
OUT <- file.path(CROSS_DATA, "15K2"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
TPS <- c("4d", "7d", "14d", "21d"); LINS <- c("Adi", "Ost", "Cho")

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

later_raw <- lr %>%
  inner_join(onset %>% select(lineage, ensembl_id, last_tp, dir_sign),
             by = c("lineage", "ensembl_id")) %>%
  filter(tp > last_tp)

GRID <- data.frame(
  setting = c(
    "Primary (rec=1.00, att=0.50)",
    "Strict 21d LR only (no recurrent rescue, att=0.50)",
    "Lenient recurrent (rec=0.75, att=0.50)",
    "Stringent recurrent (rec=1.25, att=0.50)",
    "Very stringent recurrent (rec=1.50, att=0.50)",
    "Lenient attenuation (rec=1.00, att=0.25)",
    "Stringent attenuation (rec=1.00, att=0.75)"
  ),
  rec_thr = c(1.00, Inf, 0.75, 1.25, 1.50, 1.00, 1.00),
  att_thr = c(0.50, 0.50, 0.50, 0.50, 0.50, 0.25, 0.75),
  stringsAsFactors = FALSE
)

cnt_rows <- list()
ost_rows <- list()

for (i in seq_len(nrow(GRID))) {
  st <- GRID$setting[i]; rt <- GRID$rec_thr[i]; at <- GRID$att_thr[i]
  lat <- later_raw %>%
    group_by(lineage, ensembl_id) %>%
    summarise(
      any_reversed  = any(sign(own_lfc) != dir_sign & abs(own_lfc) >= at & did_min >= at, na.rm = TRUE),
      any_recurrent = if (is.finite(rt)) any(sign(own_lfc) == dir_sign & abs(own_lfc) >= rt & did_min >= rt, na.rm = TRUE) else FALSE,
      any_weak_same = any(sign(own_lfc) == dir_sign & (abs(own_lfc) >= at | did_min >= at), na.rm = TRUE),
      .groups = "drop")

  cls <- onset %>% left_join(lat, by = c("lineage", "ensembl_id")) %>%
    mutate(
      layer = case_when(
        stratum == "late (14-21 d)" & (dir_consistent %in% TRUE) ~ "late (14-21 d)",
        !(dir_consistent %in% TRUE) ~ "reversed",
        stratum == "early, persistent" ~ "persistent or recurrent",
        any_recurrent %in% TRUE ~ "persistent or recurrent",
        any_reversed %in% TRUE ~ "reversed",
        any_weak_same %in% TRUE ~ "attenuated",
        TRUE ~ "confirmed transient"))

  cnt <- cls %>% group_by(lineage, layer) %>% summarise(n = n(), .groups = "drop") %>%
    group_by(lineage) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup() %>%
    mutate(setting = st, rec_thr = rt, att_thr = at)
  cnt_rows[[st]] <- cnt

  ost_up <- cls %>% filter(lineage == "Ost", layer == "persistent or recurrent", direction == "Up")
  ost_dn <- cls %>% filter(lineage == "Ost", layer == "persistent or recurrent", direction == "Down")
  ost_rows[[st]] <- data.frame(
    setting = st, rec_thr = rt, att_thr = at,
    ost_persistent_total = nrow(ost_up) + nrow(ost_dn),
    ost_persistent_up = nrow(ost_up),
    ost_persistent_down = nrow(ost_dn),
    ost_up_symbols = paste(sort(ost_up$symbol), collapse = "; "),
    stringsAsFactors = FALSE)
}

sens_cnt <- bind_rows(cnt_rows)
sens_ost <- bind_rows(ost_rows)
write.csv(sens_cnt, file.path(OUT, "15K3_layer_sensitivity_counts.csv"), row.names = FALSE)
write.csv(sens_ost, file.path(OUT, "15K3_ost_persistent_up_sensitivity.csv"), row.names = FALSE)

wide_pct <- sens_cnt %>%
  select(setting, lineage, layer, pct) %>%
  pivot_wider(names_from = layer, values_from = pct, values_fill = 0)

sink(file.path(OUT, "15K3_SUMMARY.txt"))
cat("15K3 Temporal Layer Threshold Sensitivity Analysis\n---\n\n")
cat("Layer percentages across threshold settings:\n")
print(as.data.frame(wide_pct), row.names = FALSE)
cat("\nOsteogenic persistent/recurrent counts across threshold settings:\n")
print(as.data.frame(sens_ost), row.names = FALSE)
sink()

log_step(STEP, "Threshold sensitivity analysis completed")
