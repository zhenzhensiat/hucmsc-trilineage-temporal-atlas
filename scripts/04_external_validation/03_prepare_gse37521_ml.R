# Extract multilineage MSC samples from the GSE37521 RPM matrix.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

STEP <- "15G_PREP_37521"
EXT  <- file.path(BASE_DIR, "ExternalValidation15")
src  <- file.path(EXT, "GSE37521")
dst  <- file.path(EXT, "GSE37521_ML"); dir.create(dst, showWarnings = FALSE, recursive = TRUE)

rpm <- list.files(src, pattern = "RPM.*[.]txt[.]gz$", full.names = TRUE)
if (!length(rpm)) stop("GSE37521 RPM file not found in ", src)
map_f <- file.path(src, "GSE37521_sample_map.csv")
if (!file.exists(map_f)) stop("Run 15D first: it writes GSE37521_sample_map.csv")
smap <- read.csv(map_f, stringsAsFactors = FALSE)

hl  <- readLines(gzfile(rpm[1]), n = 10)
fld <- function(i) { v <- strsplit(hl[i], "\t", fixed = TRUE)[[1]]; length(v) <- 106; v[11:106] }
bc  <- fld(4); bc <- bc[!is.na(bc) & nzchar(bc)]
dat <- read.delim(gzfile(rpm[1]), skip = 11, header = FALSE, fill = TRUE,
                  stringsAsFactors = FALSE, check.names = FALSE)
X <- as.matrix(dat[, 11:(10 + length(bc))]); storage.mode(X) <- "double"
colnames(X) <- bc
genes <- as.character(dat[[1]])
keep_row <- !grepl("^RNA_SPIKE|^ERCC|^SingleRead", genes) & !is.na(genes) & nzchar(genes)
X <- X[keep_row, , drop = FALSE]; genes <- genes[keep_row]
ok <- rowSums(is.na(X)) == 0
X <- X[ok, , drop = FALSE]; genes <- genes[ok]

ss <- smap[smap$cell_type == "MSC" & smap$lineage %in% c("Adi", "Ost", "Cho") &
             !is.na(smap$day) & smap$day >= 3 & smap$day <= 7 & smap$GSM %in% colnames(X), ]
if (nrow(ss) < 6) stop("fewer than 6 MSC samples on days 3-7 - check GSE37521_sample_map.csv")
tab <- table(ss$lineage, ss$donor)
log_step(STEP, paste("samples per lineage x donor (days 3-7):", paste(capture.output(print(tab)), collapse = " | ")))

out <- data.frame(gene = genes, X[, ss$GSM, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
write.csv(out, file.path(dst, "GSE37521_ML_expression.csv"), row.names = FALSE)
write.csv(data.frame(sample = ss$GSM, lineage = ss$lineage, day = 37, donor = ss$donor,
                     day_actual = ss$day, stringsAsFactors = FALSE),
          file.path(dst, "sample_sheet.csv"), row.names = FALSE)
log_step(STEP, sprintf("GSE37521_ML: %d genes x %d samples written to %s", nrow(out), nrow(ss), dst))
