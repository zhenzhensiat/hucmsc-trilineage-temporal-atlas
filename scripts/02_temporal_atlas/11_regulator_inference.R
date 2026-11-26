# Transcription-factor activity inference from DiD statistics using decoupleR and DoRothEA.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(decoupleR); library(dorothea) })
select <- dplyr::select; filter <- dplyr::filter

STEP <- "15Q"; FIG_SUB <- "15Q_Regulators"
OUT <- file.path(CROSS_DATA, "15Q"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; SYM <- J$SYM; GENES <- J$GENES
g <- as.character(cd$group)
G <- sapply(sort(unique(g)), function(x) rowMeans(log2(tpm[, g == x, drop = FALSE] + 0.1)))
colnames(G) <- sort(unique(g))
gn <- function(L, trt, tp) paste(L, trt, tp, sep = "_")

conds <- c()
mat <- NULL
for (L in LINS) for (tp in TPS) {
  own_L <- G[, gn(L, "Induced", tp)] - G[, gn(L, "Control", tp)]
  oth <- rowMeans(sapply(setdiff(LINS, L), function(M) G[, gn(M, "Induced", tp)] - G[, gn(M, "Control", tp)]))
  v <- own_L - oth
  v[is.na(v)] <- 0
  mat <- cbind(mat, v)
  conds <- c(conds, paste(L, tp, sep = "_"))
}
colnames(mat) <- conds
rownames(mat) <- GENES
sym <- unname(SYM[GENES]); sym[is.na(sym) | sym == ""] <- GENES

o <- order(sym, -rowMeans(abs(mat)))
mat <- mat[o, , drop = FALSE]; sym <- sym[o]
keep <- !duplicated(sym)
mat <- mat[keep, , drop = FALSE]; rownames(mat) <- sym[keep]

data(dorothea_hs, package = "dorothea")
net <- dorothea_hs %>% filter(confidence %in% c("A", "B", "C")) %>%
  transmute(source = tf, target = target, mor = mor)
acts <- run_ulm(mat = mat, network = net, .source = "source", .target = "target",
                .mor = "mor", minsize = 10)
acts <- acts %>% separate(condition, into = c("lineage", "time"), sep = "_", remove = FALSE) %>%
  mutate(time = factor(time, levels = TPS), lineage = factor(lineage, levels = LINS))
write.csv(acts, file.path(OUT, "15Q_tf_activity.csv"), row.names = FALSE)

top_tf <- acts %>% group_by(source) %>% summarise(v = sd(score, na.rm = TRUE), .groups = "drop") %>%
  slice_max(v, n = 30) %>% pull(source)
hm <- acts %>% filter(source %in% top_tf) %>%
  mutate(cond = factor(paste(lineage, time, sep = " "), levels = unlist(lapply(LINS, function(L) paste(L, TPS)))),
         source = factor(source, levels = rev(top_tf)))
p <- ggplot(hm, aes(cond, source, fill = score)) +
  geom_tile() + scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35") +
  labs(x = NULL, y = NULL, fill = "TF activity\n(ULM score)") + theme15 +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_cross_fig(p, "15Q_tf_activity_heatmap", FIG_SUB, width = 7.5, height = 6.5)

sink(file.path(OUT, "15Q_SUMMARY.txt"))
cat("15Q transcription-factor activity inference (dorothea A/B/C, decoupleR ULM)\n")
cat("---\n\n")
cat("Conditions:", paste(conds, collapse = ", "), "\n")
cat("Regulons used:", length(unique(net$source)), "TFs;", nrow(net), "edges\n\n")
cat("Top variable TFs:\n"); print(as.data.frame(top_tf), row.names = FALSE)
sink()
log_step(STEP, "15Q done")
