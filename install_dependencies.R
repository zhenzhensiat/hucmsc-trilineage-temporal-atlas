# Install CRAN and Bioconductor dependencies required by the cross-lineage atlas pipeline

cran_pkgs <- c(
  "ashr", "circlize", "dplyr", "ggplot2", "ggrepel", "msigdbr", "openxlsx",
  "patchwork", "pheatmap", "ragg", "RColorBrewer", "scales", "stringr",
  "tidyr", "VennDiagram"
)

bioc_pkgs <- c(
  "airway", "AnnotationDbi", "clusterProfiler", "ComplexHeatmap", "decoupleR",
  "DESeq2", "dorothea", "edgeR", "enrichplot", "illuminaHumanv3.db", "limma",
  "org.Hs.eg.db", "SummarizedExperiment"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) {
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
}

message("Dependency check complete.")
