#### Figure 3 (exact) — Panels a & b, all three samples P1CRC / P2CRC / P5CRC
## Panel a: 8um bins colored by unsupervised Level 2 clustering (sketch labels)
## Panel b: 8um bins colored by deconvolution cell type (singlets)
## Labels come from the authors' published MetaData/*_Metadata.parquet (no recompute).

library(Seurat)
library(scattermore)
library(tidyverse)
library(arrow)
library(patchwork)

# --- Paths (override via environment variables, or edit the defaults) ---
METHODS_DIR  <- path.expand(Sys.getenv("HCC_METHODS",  "~/Methods"))   # holds AuxFunctions.R
METADATA_DIR <- path.expand(Sys.getenv("HCC_METADATA", "~/MetaData"))  # holds *_Metadata.parquet
VISIUMHD_DIR <- path.expand(Sys.getenv("HCC_VISIUMHD", "~/VisiumHD"))  # holds PatientCRC*/outs/...
outdir       <- path.expand(Sys.getenv("HCC_OUTDIR",   "figures"))     # output PNGs

source(file.path(METHODS_DIR, "AuxFunctions.R"))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

Samples <- tribble(
  ~label,   ~dir,
  "P1CRC",  "PatientCRC1",
  "P2CRC",  "PatientCRC2",
  "P5CRC",  "PatientCRC5",
)

# Global factor levels so colors + legends are identical across samples
L2levels  <- names(ColorsExtra())

# Deconvolution legend: only the cell types actually present as singlets (drops the
# junk palette entries "cell"/"Undetermined"/"Unknwon I (Immune)"), with the paper's
# polished display names.
DecPresent <- sort(unique(unlist(lapply(Samples$label, function(s) {
  p <- read_parquet(file.path(METADATA_DIR, sprintf("%s_Metadata.parquet", s)))
  unique(na.omit(p$DeconvolutionLabel1[p$tissue == 1 & p$DeconvolutionClass == "singlet"]))
}))))
DecLevels <- DecPresent
DecRelabel <- c(
  "CD4 T cell" = "CD4+ T cell", "CD8 T cell" = "CD8+ T cell",
  "Enteric Glial" = "Enteric glial", "Lymphatic Endothelial" = "Lymphatic endothelial",
  "Proliferating Fibroblast" = "Proliferating fibroblast",
  "Proliferating Immune II" = "Proliferating immune II",
  "Proliferating Macrophages" = "Proliferating macrophages",
  "SM Stress Response" = "SM stress response", "Smooth Muscle" = "Smooth muscle",
  "Vascular Fibroblast" = "Vascular fibroblast")
relab <- function(x) ifelse(x %in% names(DecRelabel), DecRelabel[x], x)

# Custom hierarchical "Unsupervised clustering" legend (Level1 rows x numbered swatches)
buildClusterLegend <- function() {
  groups <- tibble(
    disp = c("B cells","Endothelial","Fibroblast","Intestinal epithelial","Myeloid",
             "Neuronal","Smooth muscle","T cells","Tumor","Unknown"),
    key  = c("Bcells","Endothelial","Fibroblast","IntestinalEpithelial","Myeloid",
             "Neuronal","SmoothMuscle","Tcells","Tumor","Unknown"),
    n    = c(5, 4, 3, 6, 3, 2, 5, 4, 4, 7))
  df <- groups %>%
    mutate(idx = purrr::map(n, ~ 0:(.x - 1))) %>% tidyr::unnest(idx) %>%
    mutate(col  = ColorsExtra()[paste0(key, "-", idx)],
           disp = factor(disp, levels = rev(groups$disp)))
  ggplot(df, aes(idx, disp)) +
    geom_tile(aes(fill = col), color = "white", width = 0.92, height = 0.72) +
    geom_text(aes(label = idx), size = 2.5) +
    scale_fill_identity() +
    scale_x_continuous(breaks = NULL, expand = expansion(add = c(0.5, 0.5))) +
    labs(x = NULL, y = NULL, title = "Unsupervised clustering") +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(),
          axis.text.y = element_text(hjust = 1, size = 9),
          plot.title = element_text(face = "bold", size = 11))
}

makeMaps <- function(label, dir) {
  DF <- GenerateSampleData(file.path(VISIUMHD_DIR, dir, "outs/"))$bcs
  MD <- read_parquet(file.path(METADATA_DIR, sprintf("%s_Metadata.parquet", label)))
  idx <- match(DF$barcode, MD$barcode)
  DF$Level2          <- factor(MD$UnsupervisedL2[idx],     levels = L2levels)
  DF$DeconvolutionClass <- MD$DeconvolutionClass[idx]
  DF$DeconvolutionL1 <- factor(MD$DeconvolutionLabel1[idx], levels = DecLevels)

  base <- list(
    geom_scattermore(pointsize = 2.4, pixels = rep(1600, 2)),
    coord_cartesian(expand = FALSE), xlab(""), ylab(""),
    theme_minimal(base_size = 10),
    theme(axis.text = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold")))

  a <- DF %>% filter(tissue == 1) %>%
    ggplot(aes(imagecol_scaled, -imagerow_scaled, color = Level2)) + base +
    scale_color_manual(values = ColorsExtra(), drop = FALSE, na.translate = FALSE) +
    ggtitle(label) + NoLegend()   # legend replaced by custom buildClusterLegend()

  b <- DF %>% filter(tissue == 1 & DeconvolutionClass == "singlet") %>%
    ggplot(aes(imagecol_scaled, -imagerow_scaled, color = DeconvolutionL1)) + base +
    scale_color_manual(values = ColorPalette(), breaks = DecPresent,
                       labels = relab(DecPresent), drop = TRUE, na.translate = FALSE) +
    labs(color = "Deconvolution") + ggtitle(label) +
    guides(color = guide_legend(override.aes = list(size = 2), ncol = 2))

  list(a = a, b = b)
}

maps <- Map(makeMaps, Samples$label, Samples$dir)

rowA <- (maps[["P1CRC"]]$a | maps[["P2CRC"]]$a | maps[["P5CRC"]]$a | buildClusterLegend()) +
  plot_layout(widths = c(1, 1, 1, 0.9))
rowB <- (maps[["P1CRC"]]$b | maps[["P2CRC"]]$b | maps[["P5CRC"]]$b) +
  plot_layout(guides = "collect")

ggsave(file.path(outdir, "Figure3_a_AllSamples_Level2.png"),       rowA, width = 22, height = 6, dpi = 200, bg = "white")
ggsave(file.path(outdir, "Figure3_b_AllSamples_Deconvolution.png"), rowB, width = 18, height = 6, dpi = 200, bg = "white")

cat("Panels a & b (3 samples) written.\n")
