# Microglia single‑cell RNA‑seq reanalysis (R/Seurat)

> **TL;DR**: I reprocessed the Hammond *et al.* mouse microglia scRNA‑seq dataset using a PCA→UMAP pipeline (instead of ICA→t‑SNE), then clustered with Louvain and compared cluster‑level DE genes and microglial state diversity across age and injury. Results broadly replicate the original study, with clear age/treatment structure and overlapping marker sets.

---

## ⭐️ Highlights
- **Alt. pipeline**: PCA (50 PCs) → UMAP (top ~20 PCs) → Louvain clustering (resolution ~0.8).
- **Scale**: ~96k cells input → non‑microglia removed → ~61k microglia analyzed.
- **Clusters**: 20 transcriptomic clusters (similar magnitude to the paper’s ~13).
- **Overlap with paper**: 8/10 cluster‑specific DE genes recovered; strongest includes **Spp1 (early postnatal)**, **Ccl4 (aging)**, **Hmox1 (embryonic)**.
- **Diversity**: Normalized Shannon entropy is highest early, drops in adulthood, with a modest uptick in 18‑month mice; saline WM > LPC WM by this metric.

---

## 🎯 Goals
1. Reproduce core biological signals using a modern, common workflow (PCA/UMAP) in **Seurat**.
2. Compare clusters/markers vs. the original ICA/t‑SNE analysis.
3. Quantify **state diversity** across age & injury via **Shannon entropy**.

---

## 📦 Repo structure
```
.
├─ README.md                      # You are here
├─ renv.lock                      # R package lockfile for reproducibility
├─ _targets.R                     # {targets} pipeline (optional)
├─ data/
│  ├─ raw/                        # GSE121654 DGE files (not committed)
│  └─ processed/                  # serialized Seurat objects / tables
├─ R/
│  ├─ 00_utils.R                  # I/O, plotting helpers, theming
│  ├─ 10_qc_normalize.R           # QC filters, SCTransform/logNorm
│  ├─ 20_dimred_cluster.R         # PCA/UMAP, neighbors, Louvain
│  ├─ 30_markers_entropy.R        # FindAllMarkers, entropy by group
│  └─ 40_figures.R                # UMAPs, heatmaps, barplots
├─ scripts/
│  ├─ 01_download_geo.R           # fetch + unpack GSE121654
│  └─ 02_make_seurat.R            # merge to Seurat, save RDS
├─ figs/
│  ├─ elbow_pca_round2.png
│  ├─ umap_clusters.png
│  ├─ umap_by_group.png
│  ├─ heatmap_group_by_cluster.png
│  ├─ degenes_umap.png
│  └─ shannon_entropy_bar.png
└─ proj1.Rmd                      # Project write‑up (R Markdown)
```

> **Note**: raw data files are not tracked; use `scripts/01_download_geo.R` to reproduce.

---

## 🧰 Environment
- R ≥ 4.3, RStudio (server or desktop)
- **Key R pkgs**: `Seurat`, `SeuratObject`, `tidyverse`, `patchwork`, `Matrix`, `data.table`, `ggplot2`, `cli`, `janitor`, `entropy`, `glue`, `readr`
- Reproducibility via **renv**:
  ```r
  install.packages("renv")
  renv::init()         # or renv::restore() if lockfile included
  ```

---

## 🔬 Methods (Seurat)
1. **Import & merge**: load DGE matrices from 41 mouse samples; construct a single Seurat object with sample metadata (age, tissue, treatment).
2. **QC filtering**: drop cells with < ~650 detected genes; drop genes detected in < ~20 cells; remove non‑microglia clusters using canonical markers (e.g., **Tubb3**, **Meg3**, **Dcx** for neurons; **Gfap** astrocytes; **Olig1** oligodendrocytes; **Vtn** endothelial).
3. **Normalize & scale**: log‑normalize (scale factor 1e4) then `ScaleData` (or `SCTransform` alternative).
4. **PCA**: compute 50 PCs; inspect elbow; retain ~20 for UMAP.
5. **Neighbors & clusters**: Louvain/SNN with resolution ~0.8 → ~20 clusters.
6. **UMAP**: 2D projection for visualization; color by cluster or sample group.
7. **Markers**: `FindAllMarkers` (Wilcoxon) to identify cluster‑specific DE genes.
8. **Diversity**: compute **Shannon entropy** per age/treatment group from cluster proportions (optionally normalized by group size).

> See `R/` scripts for step‑by‑step code; `figs/` contains exported figures.

---

## 📈 Results (selected)
- **Scale & filtering**: ~96k cells input; after QC + non‑microglia removal → **~61k** microglia retained.
- **Clusters**: **20** transcriptomic clusters; clear separation between **embryonic (E14.5)** / **early postnatal (P4/P5)** vs **adult (P30/P100/18mo)**; distinct **WM control vs LPC** signatures.
- **Markers** (subset): overlap with published cluster DE includes **Spp1** (postnatal), **Ccl4** (aging), **Hmox1** (embryonic); additional significant DE: **Ifi27l2a, Cenpa, Rrm2, Fabp5, Ms4a7**.
- **Diversity**: **entropy highest in early life**, lowest in adulthood, modest **uptick at 18 months**; **saline WM > LPC WM** by entropy (consistent with more uniform immune activation in LPC lesions).

> Figures: see `figs/umap_clusters.png`, `figs/umap_by_group.png`, `figs/heatmap_group_by_cluster.png`, `figs/degenes_umap.png`, `figs/shannon_entropy_bar.png`.

---

## 🗂️ Data
- Source: **GSE121654** (Hammond *et al.*, Immunity 2019). Use `scripts/01_download_geo.R` to download; respect GEO data use policies.

---

## ▶️ Quickstart
```r
# 0) clone repo, open in RStudio
# 1) env
install.packages(c("renv","Seurat","tidyverse","entropy"))
renv::init()
# 2) data
source("scripts/01_download_geo.R")   # downloads & unpacks
source("scripts/02_make_seurat.R")    # builds Seurat object(s)
# 3) analysis
source("R/10_qc_normalize.R")
source("R/20_dimred_cluster.R")
source("R/30_markers_entropy.R")
source("R/40_figures.R")              # exports to figs/
```

---

## 🧪 Reproducible figure calls (examples)
```r
# Elbow plot (round 2 PCA)
ElbowPlot(obj, ndims = 50) + ggtitle("Elbow Plot, PCA (round 2)")

# UMAP by cluster & by sample group
DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
DimPlot(obj, reduction = "umap", group.by = "sample_group")

# Cluster x age/treatment proportions (heatmap)
props <- prop.table(table(obj$seurat_clusters, obj$sample_group), 2)
ComplexHeatmap::Heatmap(as.matrix(props))

# Top markers per cluster
markers <- FindAllMarkers(obj, only.pos = TRUE)
markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 1)

# Shannon entropy by group
library(entropy)
by_grp <- as.data.frame(prop.table(table(obj$sample_group, obj$seurat_clusters), 1))
H <- by_grp |>
  group_by(Var1) |>
  summarize(shannon = entropy::entropy.empirical(Freq))
```

---

## 📉 Limitations
- PCA vs ICA capture different signal structures; cluster identities can shift subtly.
- Entropy as diversity proxy emphasizes **evenness**; biological interpretation requires caution.
- No separate UMAP/cluster run per injury condition here (future work).

---

## 🔭 Future directions
- Curate **top 10** DE + biologically annotated markers per cluster.
- Condition‑specific embeddings (WB ctrl vs saline WM vs LPC WM).
- Integrate **cell‑cycle regression**, **doublet detection**, and **batch correction** (e.g., Harmony).
- Compare **SCTransform** vs logNorm pipelines.

---

## 📚 References
- Hammond TR *et al.* (2019) *Immunity* — GSE121654.
- Becht E *et al.* (2019) *Nat Biotechnol* — UMAP in single‑cell.
- OSCA book — Dimensionality reduction & single‑cell workflows.

---

## 📝 License
MIT (or similar). Update as appropriate.

---

## 🙌 Acknowledgements
Tufts CS‑169 Statistical Bioinformatics; Tufts HPC; R/Seurat community.

