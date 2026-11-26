# Master pipeline runner for the hUC-MSC trilineage temporal transcriptomic atlas

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "config.R")) && dirname(REPO_DIR) != REPO_DIR) {
  REPO_DIR <- dirname(REPO_DIR)
}
Sys.setenv(MSC_REPO_DIR = REPO_DIR)

BASE_DIR <- Sys.getenv("MSC_BASE_DIR", unset = file.path(REPO_DIR, "data"))
Sys.setenv(MSC_BASE_DIR = BASE_DIR)

RUN_SHARED_CORE    <- tolower(Sys.getenv("MSC_RUN_SHARED", unset = "true")) == "true"
RUN_TEMPORAL_ATLAS <- tolower(Sys.getenv("MSC_RUN_ATLAS", unset = "true")) == "true"
RUN_EXTERNAL       <- tolower(Sys.getenv("MSC_RUN_EXTERNAL", unset = "false")) == "true"
RUN_FIGURES        <- tolower(Sys.getenv("MSC_RUN_FIGURES", unset = "true")) == "true"

run_step <- function(rel_path) {
  full_path <- file.path(REPO_DIR, rel_path)
  if (!file.exists(full_path)) stop("Script not found: ", full_path)
  t0 <- Sys.time()
  message(sprintf("[%s] Running %s", format(t0, "%H:%M:%S"), rel_path))
  source(full_path, local = new.env(parent = globalenv()))
  dt <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  message(sprintf("[%s] Finished %s (%.1f min)", format(Sys.time(), "%H:%M:%S"), rel_path, dt))
}

if (RUN_SHARED_CORE) {
  shared_steps <- c(
    "scripts/01_shared_core/01_responsive_overlap.R",
    "scripts/01_shared_core/02_shared_core_direction.R",
    "scripts/01_shared_core/03_shared_core_enrichment.R",
    "scripts/01_shared_core/04_candidate_statistics.R"
  )
  for (s in shared_steps) run_step(s)
}

if (RUN_TEMPORAL_ATLAS) {
  atlas_steps <- c(
    "scripts/02_temporal_atlas/01_joint_deseq2_contrasts.R",
    "scripts/03_references_and_panel/01_reference_screening.R",
    "scripts/03_references_and_panel/02_reference_frames_loto.R",
    "scripts/02_temporal_atlas/02_subsample_robustness.R",
    "scripts/03_references_and_panel/03_composite_panel.R",
    "scripts/02_temporal_atlas/03_onset_turnover_design.R",
    "scripts/02_temporal_atlas/04_temporal_layers.R",
    "scripts/02_temporal_atlas/05_layer_sensitivity.R",
    "scripts/02_temporal_atlas/06_canonical_onset_drift.R",
    "scripts/02_temporal_atlas/07_per_timepoint_stability.R",
    "scripts/02_temporal_atlas/08_early_window_annotation.R",
    "scripts/02_temporal_atlas/09_variance_budget.R",
    "scripts/02_temporal_atlas/10_marker_calendar.R",
    "scripts/02_temporal_atlas/11_regulator_inference.R",
    "scripts/02_temporal_atlas/12_two_axis_integration.R",
    "scripts/03_references_and_panel/04_export_atlas_tables.R"
  )
  for (s in atlas_steps) run_step(s)
}

if (RUN_EXTERNAL) {
  ext_steps <- c(
    "scripts/04_external_validation/01_gse80614_airway_gse37521.R",
    "scripts/04_external_validation/02_prepare_rnaseq_cohorts.R",
    "scripts/04_external_validation/03_prepare_gse37521_ml.R",
    "scripts/04_external_validation/04_rnaseq_cohort_validation.R"
  )
  for (s in ext_steps) run_step(s)
}

if (RUN_FIGURES) {
  fig_steps <- c(
    "scripts/05_figures/figS2_msc_identity_qc.R",
    "scripts/05_figures/fig1_design_overview.R",
    "scripts/05_figures/fig2_async_onset.R",
    "scripts/05_figures/fig3_transient_layers.R",
    "scripts/05_figures/fig4_convergence.R",
    "scripts/05_figures/fig5_marker_calendar.R",
    "scripts/05_figures/fig6_reference_transfer.R",
    "scripts/05_figures/fig7_summary_model.R",
    "scripts/05_figures/figS_remaining_panels.R"
  )
  for (s in fig_steps) run_step(s)
}

log_dir <- file.path(BASE_DIR, "CrossLineage", "data")
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(capture.output(sessionInfo()), file.path(log_dir, "session_info.txt"))
message("Pipeline finished. Session info written to ", file.path(log_dir, "session_info.txt"))
