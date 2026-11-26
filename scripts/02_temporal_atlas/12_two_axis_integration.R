# Cross-classify METI-FS responsive sets and priority candidates against the temporal atlas.

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(clusterProfiler); library(org.Hs.eg.db); library(msigdbr) })
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count
OUT <- file.path(CROSS_DATA, "15R"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LINS <- c("Adi", "Ost", "Cho"); TPS <- c("4d", "7d", "14d", "21d")
LDIR <- c(Adi = "AdipoMSC", Ost = "OstMSC", Cho = "ChoMSC")
sink_file <- file.path(OUT, "15R_SUMMARY.txt"); S <- function(...) cat(..., "\n", file = sink_file, append = TRUE, sep = "")
if (file.exists(sink_file)) file.remove(sink_file)
S("15R METI-FS x temporal atlas integration\n---")

find1 <- function(L, fname) {
  hit <- list.files(file.path(BASE_DIR, LDIR[[L]]), pattern = paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$"),
                    recursive = TRUE, full.names = TRUE)
  if (!length(hit)) { warning(sprintf("[%s] File not found: %s", L, fname)); return(NA_character_) }
  hit[which.max(file.mtime(hit))]
}

J <- readRDS(file.path(CROSS_DATA, "15A", "15A_joint_objects.rds"))
SYM <- J$SYM; GENES <- J$GENES; tpm <- J$tpm
sym_of <- function(e) { s <- unname(SYM[e]); s[is.na(s) | s == ""] <- e[is.na(s) | s == ""]; s }
core_ids <- c(J$core_up, J$core_down)
layer <- read.csv(file.path(CROSS_DATA, "15K2", "15K2_gene_layers.csv"), stringsAsFactors = FALSE)
atlas <- read.csv(gzfile(file.path(CROSS_DATA, "15P2", "15P2_marker_atlas.csv.gz")), stringsAsFactors = FALSE)
win   <- read.csv(file.path(CROSS_DATA, "15P2", "15P2_gene_windows.csv"), stringsAsFactors = FALSE)
S("atlas columns: ", paste(names(atlas), collapse = ", "))
S("window columns: ", paste(names(win), collapse = ", "))

pool <- list(); masig <- list(); wgk <- list(); kin <- list(); fin <- list()
for (L in LINS) {
  f <- find1(L, "candidate_pool.rds")
  if (!is.na(f)) {
    p <- readRDS(f)
    cp <- if (!is.null(p$candidate_pool)) p$candidate_pool else p[[1]]
    pool[[L]] <- unique(as.character(cp)); masig[[L]] <- unique(as.character(p$masigpro_ensembl_filtered)); wgk[[L]] <- unique(as.character(p$wgcna_key_genes))
  }
  f <- find1(L, "Kinetic_v2_gene_classification.csv"); if (!is.na(f)) kin[[L]] <- read.csv(f, stringsAsFactors = FALSE)
  f <- find1(L, "Final_candidate_genes.csv");           if (!is.na(f)) fin[[L]] <- read.csv(f, stringsAsFactors = FALSE)
  S(sprintf("[%s] maSigPro %d | WGCNA key %d | pool %d | final candidates %d | kinetic rows %d", L,
            length(masig[[L]]), length(wgk[[L]]), length(pool[[L]]), if (is.null(fin[[L]])) 0 else nrow(fin[[L]]),
            if (is.null(kin[[L]])) 0 else nrow(kin[[L]])))
}

pl <- bind_rows(lapply(names(pool), function(L) {
  ly <- layer %>% filter(lineage == L) %>% select(ensembl_id, layer, onset, direction)
  data.frame(lineage = L, ensembl_id = pool[[L]], stringsAsFactors = FALSE) %>% left_join(ly, by = "ensembl_id") %>%
    mutate(layer = ifelse(is.na(layer),
                          ifelse(ensembl_id %in% GENES, "responsive, never lineage-resolving", "not in joint model"),
                          layer),
           in_shared_core = ensembl_id %in% core_ids, in_joint_model = ensembl_id %in% GENES)
}))
pool_by_layer <- pl %>% count(lineage, layer) %>% group_by(lineage) %>% mutate(frac = round(n / sum(n), 3)) %>% ungroup()
write.csv(pool_by_layer, file.path(OUT, "15R_pool_by_layer.csv"), row.names = FALSE)
S("\nCandidate pool by atlas layer:"); capture.output(print(as.data.frame(pool_by_layer)), file = sink_file, append = TRUE)

lay_in_pool <- layer %>% mutate(in_pool = mapply(function(L, e) e %in% pool[[L]], lineage, ensembl_id)) %>%
  group_by(lineage, layer) %>% summarise(n = n(), n_in_pool = sum(in_pool), frac_in_pool = round(mean(in_pool), 3), .groups = "drop")
write.csv(lay_in_pool, file.path(OUT, "15R_layer_in_pool.csv"), row.names = FALSE)
S("\nAtlas layers: fraction from the candidate pool:"); capture.output(print(as.data.frame(lay_in_pool)), file = sink_file, append = TRUE)

tcol <- intersect(c("tier1", "Tier1", "is_tier1"), names(atlas))[1]
a1 <- atlas %>% mutate(tier1 = as.logical(.data[[tcol]]), in_pool = mapply(function(L, e) e %in% pool[[L]], lineage, ensembl_id))
pt <- a1 %>% filter(tier1) %>% group_by(lineage, time) %>%
  summarise(n_tier1 = n(), n_tier1_in_pool = sum(in_pool), frac_in_pool = round(mean(in_pool), 3), .groups = "drop")
write.csv(pt, file.path(OUT, "15R_pool_tier1_by_time.csv"), row.names = FALSE)
S("\nTier 1 markers that are METI-FS pool genes:"); capture.output(print(as.data.frame(pt)), file = sink_file, append = TRUE)

if (length(kin)) {
  kk <- bind_rows(lapply(names(kin), function(L) {
    k <- kin[[L]]; idc <- intersect(c("ensembl_id", "gene_id", "gene"), names(k))[1]
    cc <- intersect(c("Macro_Category", "kinetic_class", "category", "kinetic_category", "class"), names(k))[1]
    data.frame(lineage = L, ensembl_id = k[[idc]], kinetic = k[[cc]], stringsAsFactors = FALSE)
  })) %>% left_join(layer %>% select(lineage, ensembl_id, layer), by = c("lineage", "ensembl_id")) %>%
    mutate(layer = ifelse(is.na(layer),
                          ifelse(ensembl_id %in% GENES, "never lineage-resolving", "not in joint model"),
                          layer))
  kl <- kk %>% count(lineage, kinetic, layer) %>% group_by(lineage, kinetic) %>% mutate(frac = round(n / sum(n), 3)) %>% ungroup()
  write.csv(kl, file.path(OUT, "15R_kinetic_by_layer.csv"), row.names = FALSE)
  S("\nKinetic class by atlas layer (first rows):"); capture.output(print(head(as.data.frame(kl), 60)), file = sink_file, append = TRUE)
}

f37 <- file.path(CROSS_DATA, "14B_candidate_statistics.csv")
if (file.exists(f37)) {
  cand <- read.csv(f37, stringsAsFactors = FALSE)
  lin_map <- c(Adipogenic = "Adi", Osteogenic = "Ost", Chondrogenic = "Cho")
  cand$lineage <- unname(lin_map[cand$Lineage])

  sym2ens <- function(sym, L) {
    ids <- names(SYM)[!is.na(SYM) & SYM == sym]
    ids <- ids[ids %in% GENES]
    if (!length(ids)) return(NA_character_)
    pref <- ids[ids %in% layer$ensembl_id[layer$lineage == L]]
    if (length(pref)) ids <- pref
    ids[1]
  }
  cand$ensembl_id <- mapply(sym2ens, cand$Gene, cand$lineage)
  cs <- cand %>%
    transmute(lineage, symbol = Gene, ensembl_id, source = Source,
              selecting_algorithm = SelectingAlgorithm) %>%
    left_join(layer %>% select(lineage, ensembl_id, onset, last, n_tp, direction, layer),
              by = c("lineage", "ensembl_id")) %>%
    mutate(layer = ifelse(is.na(layer), "never lineage-resolving", layer),
           in_shared_core = ensembl_id %in% core_ids)
  t1 <- a1 %>% select(lineage, ensembl_id, time, tier1, margin) %>%
    pivot_wider(names_from = time, values_from = c(tier1, margin))
  cs <- cs %>% left_join(t1, by = c("lineage", "ensembl_id"))
  tc <- paste0("tier1_", TPS)
  cs$n_tier1_timepoints <- rowSums(cs[, tc, drop = FALSE] == TRUE, na.rm = TRUE)
  write.csv(cs, file.path(OUT, "15R_candidates_status.csv"), row.names = FALSE)
  S("
Final candidates by layer:")
  capture.output(print(as.data.frame(cs %>% count(lineage, source, layer))), file = sink_file, append = TRUE)
  S("Final candidates that are Tier 1 at any time point: ",
    sum(cs$n_tier1_timepoints > 0), " of ", nrow(cs))
  S("Unmapped candidate symbols: ", sum(is.na(cs$ensembl_id)))
  capture.output(print(as.data.frame(cs[, c("lineage", "symbol", "source", "onset", "layer", "in_shared_core", tc)]), row.names = FALSE),
                 file = sink_file, append = TRUE)
}

univ <- GENES
ego <- function(ids, tag) {
  ids <- intersect(ids, univ); if (length(ids) < 10) return(NULL)
  r <- tryCatch(enrichGO(ids, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "BP", universe = univ,
                         pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE), error = function(e) NULL)
  if (is.null(r) || !nrow(as.data.frame(r))) return(NULL)
  d <- as.data.frame(r); d$set <- tag; d$n_input <- length(ids); d
}
KEGG_T2G <- tryCatch({
  kg <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
  kg <- kg[!is.na(kg$ensembl_gene) & kg$ensembl_gene != "", c("gs_name", "ensembl_gene")]
  unique(as.data.frame(kg))
}, error = function(e) { warning("msigdbr KEGG unavailable: ", conditionMessage(e)); NULL })
ekegg <- function(ids, tag) {
  ids <- intersect(ids, univ); if (length(ids) < 10 || is.null(KEGG_T2G)) return(NULL)
  r <- tryCatch(clusterProfiler::enricher(ids, TERM2GENE = KEGG_T2G, universe = univ,
                                          pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2),
                error = function(e) NULL)
  if (is.null(r) || !nrow(as.data.frame(r))) return(NULL)
  d <- as.data.frame(r); d$set <- tag; d$n_input <- length(ids); d
}
sets <- list()
dcol <- intersect(c("direction", "dir"), names(a1))[1]
for (L in LINS) for (D in c("Up", "Down")) {
  ly <- layer %>% filter(lineage == L, direction == D)
  sets[[paste(L, "persistent", D, sep = "_")]] <- ly$ensembl_id[ly$layer == "persistent or recurrent"]
  sets[[paste(L, "late", D, sep = "_")]]       <- ly$ensembl_id[grepl("^late", ly$layer)]
  sets[[paste(L, "attenuated", D, sep = "_")]] <- ly$ensembl_id[ly$layer == "attenuated"]
  wsub <- win %>% filter(lineage == L)
  sets[[paste(L, "stable", D, sep = "_")]] <- wsub$ensembl_id[wsub$stable %in% TRUE & wsub$direction_21d == D]
  sets[[paste(L, "durable", D, sep = "_")]] <- wsub$ensembl_id[wsub$durable %in% TRUE & wsub$direction_21d == D]
  for (tp in TPS) sets[[paste(L, "tier1", tp, D, sep = "_")]] <- a1$ensembl_id[a1$lineage == L & a1$time == tp & a1$tier1 & a1[[dcol]] == D]
}
GOall <- bind_rows(lapply(names(sets), function(n) { message("GO: ", n); ego(sets[[n]], n) }))
KGall <- bind_rows(lapply(names(sets), function(n) { message("KEGG: ", n); ekegg(sets[[n]], n) }))
write.csv(GOall, file.path(OUT, "15R_GO_all_sets.csv"), row.names = FALSE)
write.csv(KGall, file.path(OUT, "15R_KEGG_all_sets.csv"), row.names = FALSE)
top <- GOall %>% group_by(set) %>% slice_min(p.adjust, n = 8, with_ties = FALSE) %>% ungroup() %>%
  select(set, n_input, Description, GeneRatio, p.adjust, geneID)
write.csv(top, file.path(OUT, "15R_GO_top_terms.csv"), row.names = FALSE)
S("\nSet sizes:"); capture.output(print(sapply(sets, length)), file = sink_file, append = TRUE)
S("\nTop GO terms per set:"); capture.output(print(as.data.frame(top[, 1:5]), right = FALSE), file = sink_file, append = TRUE)
cat("15R done ->", OUT, "\n")
