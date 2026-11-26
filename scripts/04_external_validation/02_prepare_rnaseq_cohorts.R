# Standardize expression matrices and sample metadata for external RNA-seq cohorts.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

log_step("15G_PREP", "Preparing external RNA-seq inputs")
EXT <- file.path(BASE_DIR, "ExternalValidation15")

read_mat <- function(path) {
  read.delim(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
}
collapse_genes <- function(df, gene_col) {
  g <- df[[gene_col]]
  m <- as.matrix(df[, setdiff(colnames(df), gene_col), drop = FALSE])
  m <- apply(m, 2, function(x) suppressWarnings(as.numeric(x)))
  m <- matrix(m, nrow = length(g), dimnames = list(NULL, colnames(df)[-1]))
  ok <- !is.na(g) & g != ""
  m <- m[ok, , drop = FALSE]; g <- g[ok]
  agg <- rowsum(m, group = g, reorder = TRUE)
  data.frame(gene = rownames(agg), agg, check.names = FALSE, stringsAsFactors = FALSE)
}
write_mat <- function(df, path) write.csv(df, path, row.names = FALSE)

d <- file.path(EXT, "GSE204847")
if (file.exists(file.path(d, "GSE204847_Day0_Day3_EarlyRNAseq_TPM_GEO.tsv.gz"))) {
  x <- read_mat(file.path(d, "GSE204847_Day0_Day3_EarlyRNAseq_TPM_GEO.tsv.gz"))
  x <- collapse_genes(x, "gene")
  write_mat(x, file.path(d, "GSE204847_expression.csv"))
  s <- colnames(x)[-1]
  ss <- data.frame(
    sample = s,
    lineage = ifelse(grepl("d0|d3-Un|d3-DM", s), "None",
              ifelse(grepl("d3-MDI", s), "Adi",
              ifelse(grepl("d3-Cho", s), "Cho",
              ifelse(grepl("d3-Ost", s), "Ost", NA)))),
    day = ifelse(grepl("d0", s), 0, 3),
    donor = sub("^(H[0-9]+).*$", "\\1", s),
    stringsAsFactors = FALSE)
  write.csv(ss, file.path(d, "sample_sheet.csv"), row.names = FALSE)
  log_step("15G_PREP", sprintf("GSE204847: %d genes x %d samples", nrow(x), nrow(ss)))
}

d <- file.path(EXT, "GSE198275")
if (file.exists(file.path(d, "GSE198275_genes_expression_tpm.tsv.gz"))) {
  x <- read_mat(file.path(d, "GSE198275_genes_expression_tpm.tsv.gz"))
  x <- x[, setdiff(colnames(x), "transcript"), drop = FALSE]
  x <- collapse_genes(x, "gene")
  write_mat(x, file.path(d, "GSE198275_expression.csv"))
  s <- colnames(x)[-1]
  ss <- data.frame(
    sample = s,
    lineage = ifelse(grepl("^Control", s, ignore.case = TRUE), "None",
              ifelse(grepl("^Adipo", s, ignore.case = TRUE), "Adi",
              ifelse(grepl("^Osteo", s, ignore.case = TRUE), "Ost",
              ifelse(grepl("^Chondro", s, ignore.case = TRUE), "Cho", NA)))),
    day = ifelse(grepl("^Control", s, ignore.case = TRUE), 0, 3),
    donor = "1", stringsAsFactors = FALSE)
  write.csv(ss, file.path(d, "sample_sheet.csv"), row.names = FALSE)
  log_step("15G_PREP", sprintf("GSE198275: %d genes x %d samples", nrow(x), nrow(ss)))
}

d <- file.path(EXT, "GSE109503")
if (file.exists(file.path(d, "GSE109503_norm.data.txt.gz"))) {
  x <- read_mat(file.path(d, "GSE109503_norm.data.txt.gz"))
  x <- x[, setdiff(colnames(x), "geneID"), drop = FALSE]
  x <- collapse_genes(x, "geneName")
  write_mat(x, file.path(d, "GSE109503_expression.csv"))
  s <- colnames(x)[-1]
  ss <- data.frame(
    sample = s,
    lineage = ifelse(sub("^D[0-9]+D", "", s) == "0", "None", "Cho"),
    day = suppressWarnings(as.numeric(sub("^D[0-9]+D", "", s))),
    donor = sub("^D([0-9]+)D.*$", "D\\1", s),
    stringsAsFactors = FALSE)
  write.csv(ss, file.path(d, "sample_sheet.csv"), row.names = FALSE)
  log_step("15G_PREP", sprintf("GSE109503: %d genes x %d samples", nrow(x), nrow(ss)))
}

d <- file.path(EXT, "GSE198481")
f37 <- file.path(d, "GSE198481_Donor37_gene_expression_tpm.tsv.gz")
f45 <- file.path(d, "GSE198481_Donor45_gene_expression_tpm.tsv.gz")
if (file.exists(f37) && file.exists(f45)) {
  prep <- function(path, prefix) {
    x <- read_mat(path)
    x <- x[, setdiff(colnames(x), "transcript"), drop = FALSE]
    x <- collapse_genes(x, "gene")
    s <- colnames(x)[-1]
    colnames(x)[-1] <- paste0(prefix, "_", s)
    list(mat = x, samples = data.frame(
      sample = paste0(prefix, "_", s),
      lineage = ifelse(grepl("Control", s, ignore.case = TRUE), "None", "Adi"),
      day = ifelse(grepl("Control", s, ignore.case = TRUE), 0,
            suppressWarnings(as.numeric(sub(".*?([0-9]+)day.*", "\\1", s)))),
      donor = prefix, stringsAsFactors = FALSE))
  }
  a <- prep(f37, "D37"); b <- prep(f45, "D45")
  x <- merge(a$mat, b$mat, by = "gene", all = TRUE)
  x[is.na(x)] <- 0
  write_mat(x, file.path(d, "GSE198481_expression.csv"))
  ss <- rbind(a$samples, b$samples)
  write.csv(ss, file.path(d, "sample_sheet.csv"), row.names = FALSE)
  log_step("15G_PREP", sprintf("GSE198481: %d genes x %d samples", nrow(x), nrow(ss)))
}

log_step("15G_PREP", "COMPLETE")
