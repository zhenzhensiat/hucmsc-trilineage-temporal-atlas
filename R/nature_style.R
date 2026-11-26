# Unified BMC/SCRT publication visual design system, CVD-safe palettes, and 170 mm figure exporter

NAT_WIDTH_MM <- 170
NAT_WIDTH_IN <- NAT_WIDTH_MM / 25.4
NAT_BASE_PT  <- 7

NAT_PAL <- list(
  lineage = c(
    Adipogenic   = "#C84B31",
    Osteogenic   = "#2E78A6",
    Chondrogenic = "#1B8A75"
  ),
  lineage_short = c(
    Adi = "#C84B31",
    Ost = "#2E78A6",
    Cho = "#1B8A75"
  ),
  method = c(
    conventional = "#B8C0C8",
    framework    = "#1E3A5F"
  ),
  direction = c(
    up      = "#D4784C",
    down    = "#4A6FA5",
    neutral = "#8C96A0",
    pale    = "#D5DAE0"
  ),
  budget = c(
    drift    = "#B0B8C1",
    shared   = "#E08E6D",
    specific = "#1E3A5F"
  ),
  layers = c(
    "persistent or recurrent" = "#1E3A5F",
    "late (14-21 d)"          = "#E08E6D",
    "attenuated"              = "#3F8F7F",
    "confirmed transient"     = "#C9D3E0",
    "reversed"                = "#7A5C3E"
  ),
  kinetics = c(
    "Sustained-Up"     = "#A63D2F",
    "Sustained-Down"   = "#1E3A5F",
    "Early-Onset-Up"   = "#D4784C",
    "Early-Onset-Down" = "#5B84B1",
    "Late-Onset-Up"    = "#EFC0A8",
    "Late-Onset-Down"  = "#B8CDE2"
  ),
  pair_conv = c(
    "All three" = "#1E3A5F",
    "Adi-Ost"   = "#9E4B6C",
    "Ost-Cho"   = "#2E78A6",
    "Adi-Cho"   = "#8C7460"
  ),
  events = c(
    "Induction control" = "#8C7460",
    "Lineage-resolving" = "#1E3A5F",
    "Canonical marker"  = "#9E4B6C"
  ),
  two_axis = c(
    hub    = "#9E4B6C",
    sparse = "#5B84B1",
    muted  = "#9AA5B1",
    navy   = "#1E3A5F"
  ),
  go_low  = "#F2D5C9",
  go_high = "#8F2D24",
  hm_low  = "#2B5C8F",
  hm_mid  = "#F8F9FA",
  hm_high = "#B23A3A",
  cal_low = "#F4F6F9",
  cal_hi  = "#1E3A5F",
  ink     = "#1A2433",
  sub_ink = "#4E5968",
  grid    = "#ECEFF2",
  ctrl    = "#6E7781"
)

NAT_LTY <- list(
  pair_conv = c(
    "All three" = "solid",
    "Adi-Ost"   = "dashed",
    "Ost-Cho"   = "dotdash",
    "Adi-Cho"   = "dotted"
  )
)

theme_nature <- function(base_size = NAT_BASE_PT, grid_y = TRUE) {
  grid_el <- if (grid_y) element_line(colour = NAT_PAL$grid, linewidth = 0.25) else element_blank()
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text                 = element_text(colour = NAT_PAL$ink, family = "sans"),
      plot.title           = element_text(size = base_size + 0.5, face = "bold", colour = NAT_PAL$ink,
                                          hjust = 0, margin = margin(b = 2.5)),
      plot.subtitle        = element_text(size = base_size - 0.5, colour = NAT_PAL$sub_ink,
                                          hjust = 0, margin = margin(b = 2.5)),
      plot.title.position  = "panel",
      axis.line            = element_line(colour = "#222222", linewidth = 0.36),
      axis.ticks           = element_line(colour = "#222222", linewidth = 0.30),
      axis.ticks.length    = unit(2.0, "pt"),
      axis.title           = element_text(size = base_size, face = "plain", colour = NAT_PAL$ink),
      axis.title.x         = element_text(margin = margin(t = 2.5)),
      axis.title.y         = element_text(angle = 90, vjust = 0.5, margin = margin(r = 3.5)),
      axis.text            = element_text(size = base_size - 0.8, colour = "#333B46"),
      panel.grid.major.y   = grid_el,
      panel.grid.major.x   = element_blank(),
      panel.grid.minor     = element_blank(),
      panel.background     = element_rect(fill = "white", colour = NA),
      plot.background      = element_rect(fill = "white", colour = NA),
      strip.background     = element_rect(fill = "#F4F6F8", colour = NA),
      strip.text           = element_text(size = base_size - 0.3, face = "bold", colour = NAT_PAL$ink,
                                          margin = margin(t = 2.2, b = 2.2, l = 2.5, r = 2.5)),
      panel.spacing        = unit(4.5, "pt"),
      legend.background    = element_blank(),
      legend.key           = element_blank(),
      legend.title         = element_text(size = base_size - 0.5, face = "bold", colour = NAT_PAL$ink),
      legend.text          = element_text(size = base_size - 0.7, colour = NAT_PAL$ink),
      legend.key.size      = unit(7.0, "pt"),
      legend.spacing.x     = unit(3, "pt"),
      legend.spacing.y     = unit(2, "pt"),
      legend.margin        = margin(0, 0, 1.5, 0),
      legend.box.margin    = margin(0, 0, 1.5, 0),
      plot.tag             = element_text(size = base_size + 1.8, face = "bold", colour = "#000000"),
      plot.tag.position    = c(0, 1),
      plot.margin          = margin(2.5, 4.5, 2.5, 3.5, "pt")
    )
}

theme_nature_heatmap <- function(base_size = NAT_BASE_PT) {
  theme_nature(base_size = base_size, grid_y = FALSE) +
    theme(
      axis.line    = element_blank(),
      axis.ticks   = element_line(colour = "#444B54", linewidth = 0.28),
      panel.border = element_rect(colour = "#CBD2D9", fill = NA, linewidth = 0.35)
    )
}

nature_tag_theme <- function() {
  theme(
    plot.tag          = element_text(size = NAT_BASE_PT + 1.8, face = "bold", colour = "#000000"),
    plot.tag.position = c(0, 1)
  )
}

save_nature_fig <- function(plot_obj, filename, subdir = "main_figures",
                            width_mm = NAT_WIDTH_MM, height_mm = 180, dpi = 300) {
  out_dir <- file.path(CROSS_FIG, subdir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  pdf_path <- file.path(out_dir, paste0(filename, ".pdf"))
  png_path <- file.path(out_dir, paste0(filename, ".png"))
  if (.Platform$OS.type == "windows") {
    ggsave(pdf_path, plot = plot_obj, width = w_in, height = h_in, device = cairo_pdf, bg = "white")
  } else {
    ggsave(pdf_path, plot = plot_obj, width = w_in, height = h_in, device = "pdf", useDingbats = FALSE, bg = "white")
  }
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(png_path, plot = plot_obj, width = w_in, height = h_in, dpi = dpi, device = ragg::agg_png, bg = "white")
  } else {
    ggsave(png_path, plot = plot_obj, width = w_in, height = h_in, dpi = dpi, device = "png", bg = "white")
  }
  message(sprintf("Saved %s (%.0f x %.0f mm; .pdf, .png) -> %s", filename, width_mm, height_mm, out_dir))
}

dedup_go_by_jaccard <- function(df, max_n = 3, max_jacc = 0.50) {
  if (!nrow(df)) return(df)
  df <- df[order(df$p.adjust), , drop = FALSE]
  if (!"geneID" %in% names(df)) return(utils::head(df, max_n))
  chosen <- integer(0)
  sets <- list()
  for (i in seq_len(nrow(df))) {
    g <- unique(strsplit(as.character(df$geneID[i]), "/", fixed = TRUE)[[1]])
    g <- g[nzchar(g)]
    if (!length(sets)) {
      chosen <- c(chosen, i)
      sets[[length(sets) + 1]] <- g
    } else {
      ov <- vapply(sets, function(s) length(intersect(g, s)) / max(1, length(union(g, s))), numeric(1))
      if (all(ov < max_jacc)) {
        chosen <- c(chosen, i)
        sets[[length(sets) + 1]] <- g
      }
    }
    if (length(chosen) >= max_n) break
  }
  df[chosen, , drop = FALSE]
}
