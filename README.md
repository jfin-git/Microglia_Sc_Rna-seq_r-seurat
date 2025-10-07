# Microglia scRNA-seq Reanalysis (R / Seurat)

**Author:** Jules Finney  
**Course:** CS-169 Statistical Bioinformatics, Tufts University  
**Date:** December 2024  

---

## 🔬 Project Overview

This project reanalyzes the **Hammond et al. (2019)** single-cell RNA-seq dataset of mouse microglia (`GSE121654`) using modern dimensionality-reduction and clustering methods in **R + Seurat**.  
Instead of the original ICA + t-SNE approach, this workflow applies **PCA + UMAP** to explore how dimensionality-reduction choices affect microglial clustering, marker-gene identification, and diversity metrics.

---

## 🎯 Objectives
1. Reproduce the Hammond *et al.* results using a PCA/UMAP workflow.  
2. Quantify how alternative methods impact cluster identities and marker overlap.  
3. Measure **microglial diversity** across age and treatment using **Shannon entropy**.

---

## 📁 Repository Structure
```
.
├── README.md
├── .gitignore
├── R/                         # helper scripts (empty or reserved for future)
├── scripts/                   # actual analysis code
│   ├── Data_import_merge.R        # loads GEO DGE matrices & builds Seurat object
│   ├── Filtering_QC.R             # QC thresholds, filtering, log-normalization
│   ├── Filter_2_PCA.R             # secondary PCA & clustering (Louvain)
│   ├── Plotting_Analysis.R        # UMAPs, Elbow plots, Shannon entropy
│   ├── Top_Gene_Plots.R           # marker & DE gene visualizations
│   ├── Hammond_Comparison_Plots.R # cross-comparison with Hammond markers
│   └── Main_Script.R              # orchestrates full analysis
├── data/
│   ├── raw/                       # 41 GSM DGE files from GSE121654 (compressed)
│   ├── interim/                   # temporary unzipped matrices
│   ├── processed/                 # saved Seurat objects, tables (ignored)
│   └── external/                  # reference files (e.g., GTF)
├── figs/                          # exported figures (ElbowPlot, UMAPs, etc.)
├── docs/
│   ├── CS169_ProjectPart2_Finney.pdf
│   ├── CS169_ProjectPart3_Finney.pdf
│   └── cellranger_notes.txt
└── renv.lock (optional)
```

---

## 🧰 Environment

- **R 4.3+**
- **Packages:** `Seurat`, `tidyverse`, `Matrix`, `ggplot2`, `entropy`
- **Platform:** Tufts HPC (RStudio Server)

Install dependencies:
```r
install.packages(c("Seurat", "tidyverse", "entropy", "ggplot2"))
```

---

## ⚙️ Methods Summary

### Data Preprocessing
- Downloaded **41 DGE text files** from GEO accession `GSE121654`.  
- Imported into R as a list and merged into a Seurat object.  
- **Cell QC:** removed cells with < 650 detected genes.  
- **Gene QC:** removed genes expressed in < 20 cells.  
- Log-normalized (scale = 10 000), then scaled and centered across all genes.  
- Non-microglial clusters were removed by marker expression:  
  - **Neurons:** *Tubb3*, *Meg3*, *Dcx*  
  - **Astrocytes:** *Gfap*  
  - **Oligodendrocytes:** *Olig1*  
  - **Endothelial:** *Vtn*

### Dimensionality Reduction & Clustering
- **Round 1 PCA:** 50 PCs → 23 clusters (Louvain, resolution = 0.8) → removed non-microglia.  
- **Round 2 PCA:** 50 PCs → Elbow Plot identified top 20 PCs for UMAP.  
- **Final clustering:** 20 microglial clusters (Louvain, resolution = 0.8).  
- Visualization with **UMAP** (Seurat + ggplot2).

### Diversity Quantification
- Cluster-specific DE genes via `FindAllMarkers` (Wilcoxon).  
- Computed **Shannon entropy** per sample/age group from cluster proportions, normalized by cell count.

---

## 📊 Results

- **Cells analyzed:** ≈ 96 000 → 61 000 microglia after filtering.  
- **Clusters:** 20 distinct clusters (vs 13 in Hammond et al.).  
- **Marker overlap:** 8 of 10 Hammond cluster-specific DE genes reproduced, including:  
  - *Spp1* (postnatal), *Ccl4* (aging), *Hmox1* (embryonic).  
- **Additional DE genes:** *Ifi27l2a*, *Cenpa*, *Rrm2*, *Fabp5*, *Ms4a7*.  
- **Diversity:** Shannon entropy highest in early life (E14.5 / P4-5), lowest in adulthood, slight increase at 18 months.  
  - **Saline WM > LPC WM** in entropy, suggesting more phenotypic uniformity after lesion response.

**Figures:** see `figs/`
- `ElbowPlot_PCA2.png` – variance retention  
- `UMAP_Clusters.png`, `UMAP_Clusters_labeled.png` – cluster visualization  
- `UMAP_ages.png` – sample group distribution  
- `Heatmap_Cluster_by_Age.png` – cluster proportions  
- `top_genes.png`, `hamm_genes_comp.png` – marker comparisons  
- `Entropy_Bar_Chart.png` – normalized Shannon entropy  

---

## 🧠 Discussion

- PCA + UMAP identified similar biological structure to ICA + t-SNE, with clearer global separation of developmental stages.  
- Minor differences in cell removal (≈ 35 k cells) arise from variance-based PCA vs independence-based ICA.  
- Entropy trends matched Hammond’s qualitative findings except for the LPC lesion samples, where entropy decreased—interpreted as increased phenotypic uniformity during immune response (driven by *Ifit3* upregulation).  
- **Limitations:** minimal biological annotation beyond marker expression; future work should expand to top 10 genes per cluster and perform separate UMAPs for white-matter injury subsets.

---

## ▶️ Reproduce the Analysis

```r
# Run full pipeline from scripts/
source("scripts/Data_import_merge.R")
source("scripts/Filtering_QC.R")
source("scripts/Filter_2_PCA.R")
source("scripts/Plotting_Analysis.R")
source("scripts/Hammond_Comparison_Plots.R")
source("scripts/Top_Gene_Plots.R")
```

Outputs will appear under `figs/` and `data/processed/`.

---

## 📚 References
1. Colonna M., Butovsky O. (2017). *Annu Rev Immunol* 35: 441-468.  
2. Hammond T.R. *et al.* (2019). *Immunity* 50: 253-271.  
3. Amezquita R. *et al.* (2022). *Basics of Single-Cell Analysis with Bioconductor*, Ch. 4.  
4. Becht E. *et al.* (2019). *Nat Biotechnol* 37: 38-44.  
5. NCBI Gene ID 3437 (*Ifit3*).

---

## 🪪 License
MIT (or course use only).