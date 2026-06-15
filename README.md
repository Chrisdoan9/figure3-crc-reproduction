# Reproduction of Figure 3 — Human Colorectal Cancer Visium HD

An independent reproduction of **Figure 3** from:

Oliveira, M.F., Romero, J.P., Chung, M., *et al.* **High-definition spatial
transcriptomic profiling of immune cell populations in colorectal cancer.**
*Nature Genetics* (2025). https://doi.org/10.1038/s41588-025-02193-3

The scripts here regenerate the three panels of Figure 3 from the published data:

- **Panel a** — spatial maps of three CRC samples (P1CRC, P2CRC, P5CRC) at 8 µm,
  colored by unsupervised Level 2 clustering.
- **Panel b** — the same three samples colored by deconvolution cell type (singlets).
- **Panel c** — marker genes with known spatial localization (PIGR, CEACAM6, COL1A1),
  each shown as a tissue view + 250 µm inset, for all three samples.

---

The scripts **depend on and are adapted from** the official 10x Genomics companion repo:

---

## What's in this repository

| File | Description |
|------|-------------|
| `Figure3_full_AB.R` | Renders Panel a (Level 2 clustering) and Panel b (deconvolution) for the three samples, with legends matching the paper. |
| `Figure3_full_C.R`  | Renders Panel c — PIGR / CEACAM6 / COL1A1, tissue view + 250 µm inset, 3 genes × 3 samples. |
| `figures/`          | Example output PNGs. |

---

## How this reproduction works (and how it differs)

**Known differences from the published figure** (cosmetic / finishing only — the data and
labels are identical):

- No scale bars (1 mm / 80 µm) — these are manual annotations in the paper.
- No hand-drawn dashed tissue-boundary lines in Panel c.
- Panel sizing, spacing, and `scattermore` point sizes differ slightly.
- Output is raster (PNG), not the journal's vector layout.

---

- Code/methods: 10x Genomics — https://github.com/10XGenomics/HumanColonCancer_VisiumHD
- Data: GEO **GSE280318**; 10x Genomics Human CRC Visium HD dataset.
