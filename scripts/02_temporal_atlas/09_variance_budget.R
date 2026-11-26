# LMG variance budget (drift, shared, specific), absolute sums of squares, and pairwise resolution.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
STEP <- "15O2"; FIG_SUB <- "15O2_Budget"
OUT <- file.path(CROSS_DATA, "15O2"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme15 <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d")

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
tpm <- J$tpm; cd <- J$coldata; GENES <- J$GENES; CT <- J$CT; PAR <- J$PAR15
key <- function(type, tp, A, B = "NA") paste(type, tp, A, B, sep = "|")
pair_vals <- function(type, tp, L, M) {
  k1 <- key(type, tp, L, M); k2 <- key(type, tp, M, L)
  if (!is.null(CT[[k1]])) { x <- CT[[k1]]; return(list(lfc = x$log2FC, padj = x$padj)) }
  x <- CT[[k2]]; list(lfc = -x$log2FC, padj = x$padj)
}
grp <- as.character(cd$group)
G <- sapply(sort(unique(grp)), function(g) rowMeans(log2(tpm[, grp == g, drop = FALSE] + 0.1)))
rownames(G) <- rownames(tpm)
gname <- function(L, trt, tp) paste(L, trt, tp, sep = "_")
expr <- rowMeans(tpm) >= 1
own_of <- function(L, tp) G[, gname(L, "Induced", tp)] - G[, gname(L, "Control", tp)]
drift_of <- function(L, tp) G[, gname(L, "Control", tp)] - G[, gname(L, "Control", "4d")]

r2 <- function(y, X) { if (is.null(X) || ncol(X) == 0) return(0)
  f <- lm.fit(cbind(1, X), y); 1 - sum(f$residuals^2) / sum((y - mean(y))^2) }
lmg <- function(y, X) {
  p <- ncol(X); nm <- colnames(X); out <- setNames(numeric(p), nm)
  perms <- function(v) if (length(v) <= 1) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(r) c(v[i], r))))
  P <- perms(seq_len(p))
  for (o in P) { prev <- 0; for (k in seq_along(o)) { cur <- r2(y, X[, o[seq_len(k)], drop = FALSE]); out[o[k]] <- out[o[k]] + (cur - prev); prev <- cur } }
  out / length(P)
}
budget_rows <- function(L, tp, shared, specific, label) {
  drift <- drift_of(L, tp); own <- own_of(L, tp); total <- drift + own
  X <- cbind(drift = drift, shared = shared, specific = specific)[expr, ]
  if (tp == "4d") X <- X[, c("shared", "specific")]
  sh <- lmg(total[expr], X)
  data.frame(analysis = label, lineage = L, time = tp,
             lmg_drift = ifelse("drift" %in% names(sh), sh[["drift"]], 0), lmg_shared = sh[["shared"]], lmg_specific = sh[["specific"]],
             SS_total = sum(total[expr]^2), SS_drift = sum(drift[expr]^2), SS_induced = sum(own[expr]^2),
             SS_shared = sum(shared[expr]^2), SS_specific = sum(specific[expr]^2), stringsAsFactors = FALSE)
}
rows <- list()
for (tp in TPS) {
  own3 <- sapply(LINS, function(M) own_of(M, tp)); sh3 <- rowMeans(own3)
  for (L in LINS) rows[[paste("3way", L, tp)]] <- budget_rows(L, tp, sh3, own3[, L] - sh3, "three lineages")
  sh2 <- rowMeans(own3[, c("Adi", "Cho")])
  for (L in c("Adi", "Cho")) rows[[paste("pair", L, tp)]] <- budget_rows(L, tp, sh2, own3[, L] - sh2, "Adi-Cho pair")
}
bud <- bind_rows(rows)
ref <- bud$SS_induced[bud$analysis == "three lineages" & bud$lineage == "Adi" & bud$time == "4d"]
bud$induced_rel_Adi4d <- bud$SS_induced / ref
write.csv(bud, file.path(OUT, "15O2_budget_lmg_magnitude.csv"), row.names = FALSE)

pw <- list()
for (tp in TPS) for (L in LINS) {
  own <- CT[[key("own", tp, L)]]; s <- sign(own$log2FC); s[s == 0] <- 1
  deg <- own$padj < PAR$padj & abs(own$log2FC) > PAR$lfc_own
  for (M in setdiff(LINS, L)) {
    d <- pair_vals("did", tp, L, M)
    res <- deg & d$padj < PAR$padj & s * d$lfc > PAR$lfc_did
    pw[[paste(tp, L, M)]] <- data.frame(time = tp, lineage = L, versus = M, n_DEG = sum(deg), n_resolving = sum(res),
                                        frac_resolving = sum(res) / max(sum(deg), 1), stringsAsFactors = FALSE)
  }
}
pw <- bind_rows(pw) %>% mutate(time = factor(time, levels = TPS))
write.csv(pw, file.path(OUT, "15O2_pairwise_resolving_fraction.csv"), row.names = FALSE)

long <- bud %>% filter(analysis == "three lineages" | lineage %in% c("Adi", "Cho")) %>%
  pivot_longer(c(lmg_drift, lmg_shared, lmg_specific), names_to = "component", values_to = "share") %>%
  mutate(component = factor(sub("lmg_", "", component), levels = c("drift", "shared", "specific")),
         time = factor(time, levels = TPS))
p1 <- ggplot(long, aes(time, share * SS_total, fill = component)) + geom_col(width = 0.7) +
  facet_grid(analysis ~ lineage, scales = "free_y") +
  scale_fill_manual(values = c(drift = "grey55", shared = "#F39B7F", specific = "#3C5488")) +
  labs(x = NULL, y = "Sum of squares of total change (LMG-partitioned)", fill = NULL) + theme15 + theme(legend.position = "top")
save_cross_fig(p1, "15O2_budget_absolute", FIG_SUB, width = 7.5, height = 4.6)
p2 <- ggplot(pw, aes(time, frac_resolving, colour = versus, group = versus)) + geom_line() + geom_point() +
  facet_wrap(~ lineage) + labs(x = NULL, y = "Fraction of induced genes resolving against", colour = NULL) + theme15
save_cross_fig(p2, "15O2_pairwise_resolving", FIG_SUB, width = 7.5, height = 3)

sink(file.path(OUT, "15O2_SUMMARY.txt"))
cat("15O2 budget: LMG shares, magnitudes and pairwise analysis\n---\n\n")
print(as.data.frame(bud %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
cat("\nPairwise resolving fraction (own DEGs with significant DiD against one other lineage):\n")
print(as.data.frame(pw %>% mutate(frac_resolving = round(frac_resolving, 3)) %>% arrange(lineage, versus, time)), row.names = FALSE)
sink()
log_step(STEP, "15O2 done")
