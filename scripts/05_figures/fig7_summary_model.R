# Generate Figure 7 (summary model and graphical abstract of temporal lineage specificity).

REPO_DIR <- Sys.getenv("MSC_REPO_DIR", unset = getwd())
while (!file.exists(file.path(REPO_DIR, "R", "cross_setup.R")) && dirname(REPO_DIR) != REPO_DIR) REPO_DIR <- dirname(REPO_DIR)
source(file.path(REPO_DIR, "R", "cross_setup.R"))
source(file.path(REPO_DIR, "R", "nature_style.R"))

suppressPackageStartupMessages({ library(ggplot2) })
FIG_SUB <- "main_figures"

p7 <- ggplot() +
  xlim(0, 24) + ylim(0, 12.2) +
  annotate("rect", xmin = 0.2, xmax = 23.8, ymin = 10.35, ymax = 11.90, fill = "#F4F6F8", colour = "#CBD2D9", linewidth = 0.35) +
  annotate("text", x = 12.0, y = 11.42,
           label = "Shared medium components (dexamethasone, ascorbate) + culture time",
           size = 2.45, fontface = "bold", colour = NAT_PAL$ink) +
  annotate("text", x = 12.0, y = 10.75,
           label = "Shared response variance rises 37% \u2192 70% (Adi\u2013Ost 84% at 14 d)   |   Control drift accounts for 18\u201336% of change from day 7",
           size = 2.18, colour = NAT_PAL$sub_ink) +
  annotate("text", x = 4.5,  y = 9.85, label = "Day 4",  size = 2.35, fontface = "bold", colour = NAT_PAL$ink) +
  annotate("text", x = 9.5,  y = 9.85, label = "Day 7",  size = 2.35, fontface = "bold", colour = NAT_PAL$ink) +
  annotate("text", x = 15.0, y = 9.85, label = "Day 14", size = 2.35, fontface = "bold", colour = NAT_PAL$ink) +
  annotate("text", x = 20.5, y = 9.85, label = "Day 21", size = 2.35, fontface = "bold", colour = NAT_PAL$ink) +
  annotate("segment", x = 3.2, xend = 22.8, y = 9.52, yend = 9.52, colour = "#CBD2D9", linewidth = 0.45) +
  annotate("rect", xmin = 0.2, xmax = 2.8, ymin = 7.35, ymax = 9.15, fill = NAT_PAL$lineage_short[["Adi"]], colour = NA) +
  annotate("text", x = 1.5, y = 8.25, label = "Adipogenic\n(monolayer)", size = 2.25, fontface = "bold", colour = "white", lineheight = 1.05) +
  annotate("rect", xmin = 3.1, xmax = 7.4, ymin = 7.50, ymax = 9.00, fill = "#FBECE8", colour = NAT_PAL$lineage_short[["Adi"]], linewidth = 0.45) +
  annotate("text", x = 5.25, y = 8.25, label = "Immediate onset\n1,552 specific\n434 separable", size = 2.15, colour = NAT_PAL$ink, lineheight = 0.98) +
  annotate("rect", xmin = 7.8, xmax = 12.1, ymin = 7.50, ymax = 9.00, fill = "#FBECE8", colour = NAT_PAL$lineage_short[["Adi"]], linewidth = 0.45) +
  annotate("text", x = 9.95, y = 8.25, label = "Attenuation (58%)\nstill induced, less\nspecific (122)", size = 2.15, colour = NAT_PAL$ink, lineheight = 0.98) +
  annotate("rect", xmin = 12.5, xmax = 23.8, ymin = 7.50, ymax = 9.00, fill = "#F6DDD6", colour = NAT_PAL$lineage_short[["Adi"]], linewidth = 0.55) +
  annotate("text", x = 18.15, y = 8.25, label = "Sustained programme (97 late; 59 all-day markers)\nFatty-acid response, BMP inhibition (LBP, SCARA5, GREM2)\nUsable window: days 4\u201321", size = 2.15, colour = NAT_PAL$ink, lineheight = 1.04) +
  annotate("rect", xmin = 0.2, xmax = 2.8, ymin = 5.05, ymax = 6.85, fill = NAT_PAL$lineage_short[["Ost"]], colour = NA) +
  annotate("text", x = 1.5, y = 5.95, label = "Osteogenic\n(monolayer)", size = 2.25, fontface = "bold", colour = "white", lineheight = 1.05) +
  annotate("rect", xmin = 3.1, xmax = 7.4, ymin = 5.20, ymax = 6.70, fill = "#F4F6F8", colour = "#8C96A0", linewidth = 0.40, linetype = "dashed") +
  annotate("text", x = 5.25, y = 5.95, label = "Delayed onset\n13 specific (8% size)\nFKBP5 active; 0 markers", size = 2.15, colour = NAT_PAL$sub_ink, lineheight = 0.98) +
  annotate("rect", xmin = 7.8, xmax = 12.1, ymin = 5.20, ymax = 6.70, fill = "#EBF3F9", colour = NAT_PAL$lineage_short[["Ost"]], linewidth = 0.45) +
  annotate("text", x = 9.95, y = 5.95, label = "Transient wave\n1,490 specific; 160\nmarkers (64% transient)", size = 2.15, colour = NAT_PAL$ink, lineheight = 0.98) +
  annotate("rect", xmin = 12.5, xmax = 23.8, ymin = 5.20, ymax = 6.70, fill = "#DCEAF4", colour = NAT_PAL$lineage_short[["Ost"]], linewidth = 0.55) +
  annotate("text", x = 18.15, y = 5.95, label = "Restricted programme (3 markers: C4A, PARM1, SAMHD1)\nComposite 7-gene module restores discrimination (LOTO AUC 1.00)\nUsable window: days 14\u201321 (composite scoring)", size = 2.15, colour = NAT_PAL$ink, lineheight = 1.04) +
  annotate("rect", xmin = 0.2, xmax = 2.8, ymin = 2.75, ymax = 4.55, fill = NAT_PAL$lineage_short[["Cho"]], colour = NA) +
  annotate("text", x = 1.5, y = 3.65, label = "Chondrogenic\n(3D pellet)", size = 2.25, fontface = "bold", colour = "white", lineheight = 1.05) +
  annotate("rect", xmin = 3.1, xmax = 7.4, ymin = 2.90, ymax = 4.40, fill = "#E9F5F2", colour = NAT_PAL$lineage_short[["Cho"]], linewidth = 0.45) +
  annotate("text", x = 5.25, y = 3.65, label = "Acute 3D wave\n2,582 specific\n668 separable (KRT17)", size = 2.15, colour = NAT_PAL$ink, lineheight = 0.98) +
  annotate("rect", xmin = 7.8, xmax = 12.1, ymin = 2.90, ymax = 4.40, fill = "#F4F6F8", colour = "#8C96A0", linewidth = 0.40, linetype = "dashed") +
  annotate("text", x = 9.95, y = 3.65, label = "Transition trough\n184 new specific\nonly 6 separable", size = 2.15, colour = NAT_PAL$sub_ink, lineheight = 0.98) +
  annotate("rect", xmin = 12.5, xmax = 23.8, ymin = 2.90, ymax = 4.40, fill = "#D5ECE6", colour = NAT_PAL$lineage_short[["Cho"]], linewidth = 0.55) +
  annotate("text", x = 18.15, y = 3.65, label = "Late matrix programme (83 late; 11 all-day markers)\nECM assembly (COL11A1, BGN, TNC, DKK2, MGP)\nUsable windows: day 4 (early) and days 14\u201321 (matrix)", size = 2.15, colour = NAT_PAL$ink, lineheight = 1.04) +
  annotate("rect", xmin = 0.2, xmax = 23.8, ymin = 0.25, ymax = 2.15, fill = NAT_PAL$method[["framework"]], colour = NA) +
  annotate("text", x = 12.0, y = 1.56,
           label = "Design rules for transcriptional differentiation assays in hUC-MSCs",
           size = 2.40, fontface = "bold", colour = "white") +
  annotate("text", x = 12.0, y = 0.80,
           label = "1. Same-day controls (avoid 611\u20131,644 baseline artefacts)   2. Parallel lineages (catch ectopic PPARG/DLX5)\n3. Window-specific markers or composite modules   4. Comparison-matched references (beat GAPDH in 30/36 LOTO tests)",
           size = 2.15, colour = "#E6EDF5", lineheight = 1.08) +
  labs(title = "Temporal architecture of trilineage specificity in hUC-MSCs") +
  theme_void(base_size = NAT_BASE_PT, base_family = "sans") +
  theme(plot.title = element_text(size = NAT_BASE_PT + 1.0, face = "bold", colour = NAT_PAL$ink, hjust = 0, margin = margin(b = 3)),
        plot.margin = margin(3, 3, 3, 3, "pt"))

save_nature_fig(p7, "Fig7_summary_model", FIG_SUB, width_mm = NAT_WIDTH_MM, height_mm = 112)
log_step("FIG7", "Figure 7 summary model saved")
