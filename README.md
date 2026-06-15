# Reproduction of Figure 3 — Human Colorectal Cancer Visium HD

An independent reproduction of **Figure 3** from:

> Oliveira, M.F., Romero, J.P., Chung, M., *et al.* **High-definition spatial
> transcriptomic profiling of immune cell populations in colorectal cancer.**
> *Nature Genetics* (2025). https://doi.org/10.1038/s41588-025-02193-3
> (Preprint: bioRxiv 2024.06.04.597233)

The scripts here regenerate the three panels of Figure 3 from the published data:

- **Panel a** — spatial maps of three CRC samples (P1CRC, P2CRC, P5CRC) at 8 µm,
  colored by unsupervised Level 2 clustering.
- **Panel b** — the same three samples colored by deconvolution cell type (singlets).
- **Panel c** — marker genes with known spatial localization (PIGR, CEACAM6, COL1A1),
  each shown as a tissue view + 250 µm inset, for all three samples.

This is a **reproduction exercise**, not original research. The analysis, cell-type
labels, color palettes, and helper functions are the work of 10x Genomics and the paper's
authors (see Attribution).

---

## ⚠️ Attribution and licensing — read first

This repository contains **only the reproduction scripts I wrote and the figures they
produce**. It deliberately does **not** redistribute any 10x Genomics code or data.

The scripts **depend on and are adapted from** the official 10x Genomics companion repo:

- **Code & methods:** https://github.com/10XGenomics/HumanColonCancer_VisiumHD
  - Released under a **custom 10x Genomics license (not open source)** — see its
    `LICENSE.md`. The plotting helpers, palettes, and metadata files are theirs.
- **Raw / processed data:**
  - GEO accession **GSE280318**:
    https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280318
  - 10x Genomics dataset page:
    https://www.10xgenomics.com/products/visium-hd-spatial-gene-expression/dataset-human-crc

To run anything here you must obtain `AuxFunctions.R`, the `*_Metadata.parquet` files, and
the Visium HD outputs **directly from the sources above**, under their respective terms.
Please review the 10x license before reusing these scripts beyond personal/educational use.

---

## What's in this repository

| File | Description |
|------|-------------|
| `Figure3_full_AB.R` | Renders Panel a (Level 2 clustering) and Panel b (deconvolution) for the three samples, with legends matching the paper. |
| `Figure3_full_C.R`  | Renders Panel c — PIGR / CEACAM6 / COL1A1, tissue view + 250 µm inset, 3 genes × 3 samples. |
| `figures/`          | Example output PNGs. |

The map-plotting code, color palettes (`ColorsExtra()`, `ColorPalette()`), and helper
functions (`GenerateSampleData()`, `PlotExpression()`, `GetSquare()`, `AddExpression()`)
are adapted from / called out of the 10x repo's `Methods/AuxFunctions.R`.

---

## Requirements

- **R ≥ 4.5** with: `Seurat` (v5), `BPCells`, `arrow`, `scattermore`, `tidyverse`,
  `patchwork`, `paletteer`, `readbitmap`, `rjson`, `hdf5r`.
- ~16 GB RAM is sufficient (the scripts use the published per-bin labels and process one
  sample at a time, so the heavy 3-sample re-clustering is not required).

```r
install.packages(c("arrow","scattermore","tidyverse","patchwork","paletteer",
                   "readbitmap","rjson","hdf5r"))
# Seurat v5 + BPCells: see https://satijalab.org/seurat/ and https://bnprks.github.io/BPCells/
```

## Setup

1. **Clone the 10x companion repo** (for `AuxFunctions.R` and the `MetaData/*.parquet`
   files):
   ```bash
   git clone https://github.com/10XGenomics/HumanColonCancer_VisiumHD.git
   ```
2. **Download the Visium HD outputs** for `PatientCRC1`, `PatientCRC2`, `PatientCRC5`
   (8 µm binned outputs) from the 10x dataset page, arranged as:
   ```
   VisiumHD/PatientCRC1/outs/binned_outputs/square_008um/
       filtered_feature_bc_matrix.h5
       filtered_feature_bc_matrix/features.tsv.gz
       spatial/{scalefactors_json.json, tissue_lowres_image.png, tissue_positions.parquet}
   ```
3. **Fix the spatial-folder layout.** `AuxFunctions.R` expects `outs/spatial/`, but the
   Visium HD outputs nest it under `outs/binned_outputs/square_008um/spatial/`. Symlink it:
   ```bash
   for p in PatientCRC1 PatientCRC2 PatientCRC5; do
     ln -sfn binned_outputs/square_008um/spatial VisiumHD/$p/outs/spatial
   done
   ```

4. **Tell the scripts where things are.** Each script resolves four locations, overridable
   via environment variables (defaults in parentheses):

   | Variable | Points to | Default |
   |----------|-----------|---------|
   | `HCC_METHODS`  | folder with `AuxFunctions.R` | `~/Methods` |
   | `HCC_METADATA` | folder with `*_Metadata.parquet` | `~/MetaData` |
   | `HCC_VISIUMHD` | folder with `PatientCRC*/outs/...` | `~/VisiumHD` |
   | `HCC_OUTDIR`   | where PNGs are written | `figures` (relative) |

   Either set these to your paths, or create the matching symlinks (`~/Methods`,
   `~/MetaData`, `~/VisiumHD`).

## Run

```bash
# using environment variables to point at your data:
HCC_METHODS=/path/to/HumanColonCancer_VisiumHD/Methods \
HCC_METADATA=/path/to/HumanColonCancer_VisiumHD/MetaData \
HCC_VISIUMHD=/path/to/VisiumHD \
Rscript Figure3_full_AB.R    # writes figures/Figure3_a_*.png and figures/Figure3_b_*.png

HCC_VISIUMHD=/path/to/VisiumHD \
HCC_METHODS=/path/to/HumanColonCancer_VisiumHD/Methods \
Rscript Figure3_full_C.R     # writes figures/Figure3_c_*.png
```

(If you set up the `~/Methods`, `~/MetaData`, `~/VisiumHD` symlinks, just run
`Rscript Figure3_full_AB.R` and `Rscript Figure3_full_C.R` with no variables.)

Panels can then be stacked into a composite with any image tool.

---

## How this reproduction works (and how it differs)

The published Figure 3 was produced by an unsupervised sketch-clustering pipeline across
all three samples (large memory/compute). Instead of recomputing that, these scripts read
the **authors' published per-bin labels** from `MetaData/*_Metadata.parquet`
(`UnsupervisedL1/L2`, `DeconvolutionClass/Label1`). Those files *are* the output of the
paper's clustering/deconvolution, so the cell-type assignments and colors match the
publication while keeping memory requirements low.

**Known differences from the published figure** (cosmetic / finishing only — the data and
labels are identical):

- No scale bars (1 mm / 80 µm) — these are manual annotations in the paper.
- No hand-drawn dashed tissue-boundary lines in Panel c.
- Panel sizing, spacing, and `scattermore` point sizes differ slightly.
- Output is raster (PNG), not the journal's vector layout.

---

## Citation

If you use or reference this reproduction, please cite the original work and data:

```bibtex
@article{Oliveira2025VisiumHD_CRC,
  title   = {High-definition spatial transcriptomic profiling of immune cell
             populations in colorectal cancer},
  author  = {Oliveira, Marco F. and Romero, Juan P. and Chung, Mirian and others},
  journal = {Nature Genetics},
  year    = {2025},
  doi     = {10.1038/s41588-025-02193-3}
}
```

- Code/methods: 10x Genomics — https://github.com/10XGenomics/HumanColonCancer_VisiumHD
- Data: GEO **GSE280318**; 10x Genomics Human CRC Visium HD dataset.

## Disclaimer

This is an unofficial, educational reproduction. It is not affiliated with or endorsed by
10x Genomics or the authors. All original code, data, and the published figure remain the
property of their respective owners under their own licenses/copyright.
