#### Figure 3 (exact) — Panel c: 3 genes x 3 samples, tissue view + inset zoom
## Rows = PIGR / CEACAM6 / COL1A1 ; columns = P1CRC, P2CRC, P5CRC (as in panel a).
## Each cell: full tissue view (grey->red expr, black inset box) + 250um inset.

library(Seurat)
library(scattermore)
library(tidyverse)
library(arrow)
library(patchwork)

# --- Paths (override via environment variables, or edit the defaults) ---
METHODS_DIR  <- path.expand(Sys.getenv("HCC_METHODS",  "~/Methods"))   # holds AuxFunctions.R
VISIUMHD_DIR <- path.expand(Sys.getenv("HCC_VISIUMHD", "~/VisiumHD"))  # holds PatientCRC*/outs/...
outdir       <- path.expand(Sys.getenv("HCC_OUTDIR",   "figures"))     # output PNGs

source(file.path(METHODS_DIR, "AuxFunctions.R"))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

Genes <- c("PIGR", "CEACAM6", "COL1A1")
SampleDir <- c(P1CRC = "PatientCRC1", P2CRC = "PatientCRC2", P5CRC = "PatientCRC5")

# Per-(sample,gene) inset center barcodes (from Figure_3.R comment table)
Centers <- list(
  P1CRC = c(PIGR = "s_008um_00314_00245-1", CEACAM6 = "s_008um_00194_00640-1", COL1A1 = "s_008um_00287_00712-1"),
  P2CRC = c(PIGR = "s_008um_00228_00549-1", CEACAM6 = "s_008um_00530_00716-1", COL1A1 = "s_008um_00347_00358-1"),
  P5CRC = c(PIGR = "s_008um_00181_00558-1", CEACAM6 = "s_008um_00146_00104-1", COL1A1 = "s_008um_00383_00204-1"))

EXPR_MAX <- 8  # shared "Normalized log expression" scale (0-8) as in the paper

tissuePlot <- function(bcs, gene, rectDF, showLeg = FALSE, rowlab = NULL) {
  p <- PlotExpression(bcs, gene, ptsize = 1.6) +
    geom_rect(aes(xmin = rectDF$Xmin, xmax = rectDF$Xmax, ymin = rectDF$Ymax, ymax = rectDF$Ymin),
              fill = NA, color = "black", linewidth = 0.3) +
    scale_color_gradient(low = "lightgray", high = "red", limits = c(0, EXPR_MAX),
                         oob = scales::squish, name = "Normalized log\nexpression") +
    coord_fixed()
  if (!is.null(rowlab))
    p <- p + ylab(rowlab) + theme(axis.title.y = element_text(angle = 90, face = "bold", size = 12))
  if (!showLeg) p <- p + NoLegend()
  p
}
insetPlot <- function(bcs, slice, gene) {
  PlotExpression(bcs[bcs$barcode %in% slice, ], gene, ptsize = 5, shape = "square") +
    scale_fill_gradient(low = "lightgray", high = "red", limits = c(0, EXPR_MAX),
                        oob = scales::squish) + coord_fixed() + NoLegend()
}
mkRect <- function(slice, bcs) data.frame(
  Xmin = min(bcs$imagecol_scaled[match(slice, bcs$barcode)]),
  Xmax = max(bcs$imagecol_scaled[match(slice, bcs$barcode)]),
  Ymin = min(-bcs$imagerow_scaled[match(slice, bcs$barcode)]),
  Ymax = max(-bcs$imagerow_scaled[match(slice, bcs$barcode)]))

# plots[[sample]][[gene]] = list(tissue=, inset=)
plots <- list()
for (s in names(SampleDir)) {
  message("Processing ", s)
  DF <- GenerateSampleData(file.path(VISIUMHD_DIR, SampleDir[s], "outs/"))$bcs
  bcs <- DF %>% filter(tissue == 1)

  counts <- Read10X_h5(file.path(VISIUMHD_DIR, SampleDir[s],
                                 "outs/binned_outputs/square_008um/filtered_feature_bc_matrix.h5"))
  obj <- CreateSeuratObject(counts = counts)
  obj <- subset(obj, cells = intersect(colnames(obj), bcs$barcode))
  obj <- NormalizeData(obj, verbose = FALSE)
  bcs <- AddExpression(bcs, obj, Genes)
  rm(counts, obj); gc(verbose = FALSE)

  plots[[s]] <- list()
  for (g in Genes) {
    slice <- GetSquare(Centers[[s]][g], 250, bcs)
    rectDF <- mkRect(slice, bcs)
    plots[[s]][[g]] <- list(tissue = tissuePlot(bcs, g, rectDF,
                                                showLeg = (s == "P5CRC" && g == "COL1A1"),
                                                rowlab = if (s == "P1CRC") g else NULL),
                            inset  = insetPlot(bcs, slice, g))
  }
}

# Assemble: one row per gene; columns P1(tissue,inset) P2(tissue,inset) P5(tissue,inset)
rowFor <- function(g) wrap_plots(
  plots$P1CRC[[g]]$tissue, plots$P1CRC[[g]]$inset,
  plots$P2CRC[[g]]$tissue, plots$P2CRC[[g]]$inset,
  plots$P5CRC[[g]]$tissue, plots$P5CRC[[g]]$inset, nrow = 1)

PanelC <- rowFor("PIGR") / rowFor("CEACAM6") / rowFor("COL1A1") +
  plot_layout(guides = "collect")

ggsave(file.path(outdir, "Figure3_c_AllSamples_Markers.png"), PanelC,
       width = 20, height = 10, dpi = 200, bg = "white")
cat("Panel c (3 genes x 3 samples) written.\n")
