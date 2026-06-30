# LIC-TLX3 — Leukemia-Initiating Cell (LIC) Analysis in T-ALL

**Author:** Guillaume P. Andrieu
**Project:** Identification and characterization of Leukemia-Initiating Cells (LIC) in T-ALL, with focus on TLX3-specific biology

---

## Overview

This repository contains the single-cell RNA-seq analysis pipeline for a cohort of pediatric/adult T-ALL patient samples spanning multiple oncogenetic subgroups (DNMT3A, HOXA9_cis, HOXB13, MLLT10r, NUP214, TLX1, TLX3, TAL_like). The central biological question is:

> **What distinguishes TLX3 leukemia-initiating cells (LIC) from other T-ALL oncotypes, and why are LIC enriched in TLX3 patients?**

The pipeline moves from raw `SCIPIO` data through `Harmony` integration, LIC identification via a composite stemness signature, and downstream characterization of TLX3 LIC biology (proliferation/quiescence balance, MYC signaling, ribosome biogenesis, differential expression, and pathway enrichment).

---

## Repository structure

This project is split across **two repositories / pipeline stages**:

1. **[scProcessR-scipio](https://github.com/guillaumeandrieu/scProcessR-scipio)** — upstream, general-purpose pipeline (separate repo). Handles per-sample QC, normalization, Harmony integration, and basic cell type calling to identify blast populations. Produces the integrated. Seurat object used as input here.
2. **This repository** — downstream, project-specific LIC analysis, built on top of the integrated object from `scProcessR-scipio`.

```
.
├── LIC_identification_composite_signature_functional_exploration.Rmd
│                                     # Main analysis script — oncotype annotation through
│                                     # LIC identification, signature scoring, DEG, and enrichment
│
├── TLX3 immature vs cortical LIC.qmd # Focus on immature vs cortical TLX3 LIC
│
├── results/
│   └── <run>/
│       ├── thresholding/            # LIC threshold sensitivity analyses
│       ├── signatures/              # Violin/scatter plots of signature scores
│       ├── DEG/                     # Marker tables, volcano plots, ORA/GSEA results
│       └── tables/                  # Summary tables (patient/cell counts, etc.)
└── README.md
```

> Per-sample QC plots, raw/normalized `.rds` objects, and integration diagnostics live in the `scProcessR-scipio` repo's own `results/` tree, not here.

---

## Pipeline summary

### Upstream: scProcessR-scipio (separate repo)
Raw `SCIPIO` output per patient is loaded, QC-filtered (`nFeature_RNA`, `nCount_RNA`, `percent.mt`), SCTransformed, and integrated across patients to correct for batch effects while preserving biological variation. Basic cell type calling (e.g. SingleR or marker-based) is used to identify and retain the blast/leukemic compartment. Output: `norm.dataset.combined.sct`, a single integrated, normalized object with UMAP (`umap.integrated`), used as the starting point for this repository.

See the [scProcessR-scipio README](https://github.com/guillaumeandrieu/scProcessR-scipio) for full details on that pipeline.

### This repository — `LIC identification with composite signature and functional exploration.Rmd`

#### Oncotype annotation (`oncoT`)
External oncotype calls (one row per `cDNA`/cell barcode in a separate metadata table) are merged into the integrated object via barcode matching, **without re-running SCT or integration**:

```r
norm.dataset.combined.sct$oncoT <-
  new_meta$OncoT[match(norm.dataset.combined.sct$cDNA, new_meta$cDNA)]
```

Levels are harmonized (`""` and `"Negative"` recoded to `"None of the above"`) and ordered consistently across all downstream plots:

```r
onco_levels <- c("DNMT3A", "HOXA9_cis", "HOXB13", "MLLT10r",
                 "NUP214", "TLX1", "TLX3", "TAL_like", "None of the above")
```

A fixed color palette (`onco_colors`) is used throughout — warm amber-to-violet gradient for the DNMT3A/HOXA9/HOXB13/MLLT10r/NUP214 cluster (related epigenetic/MLL-rearranged subtypes), red for TAL_like, pale/intense green for TLX1/TLX3, grey for unclassified cells.

### LIC identification and thresholding
LIC are identified using a **Composite LSC Z-score** signature (`Composite.LSC.Zscore`). Threshold sensitivity is assessed across a range (0.5–3.5, step 0.25) and LIC frequency per oncotype is plotted to justify the chosen cutoff.

### Signature scoring
The following Z-scored module/cell-cycle scores are computed on the LIC subset (`norm.dataset.combined.sct_LIC`) via `AddModuleScore` / `CellCycleScoring`:

| Signature | Source | Biological relevance |
|---|---|---|
| Quiescence | EPPERT_HSC / custom quiescence-up | Stem-like dormancy |
| Cell cycle / S / G2M | Seurat `cc.genes` | Proliferation |
| MYC targets | HALLMARK_MYC_TARGETS (V1 & V2) | Proliferative/anabolic drive |
| NOTCH1 | HALLMARK_NOTCH_SIGNALING | T-ALL oncogenic signaling |
| HSC / LSC | EPPERT_HSC_R / EPPERT_LSC_R | Stemness |
| Ribosomal proteins | Custom RPL/RPS gene list | Translational capacity |
| mTORC1, UPR, OXPHOS | HALLMARK gene sets | Anabolic/metabolic support of translation |

A combined **proliferation score** (mean of Z-scored S and G2M scores) is used for correlation analysis against MYC signaling, motivated by the observation of an apparent **MYC–proliferation decoupling in TLX3** relative to TLX1.

### Differential expression
Performed on the LIC subset, RNA assay (log-normalized, not SCT — `PrepSCTFindMarkers` is skipped since this dataset does not use SCTransform-corrected counts for DE testing):

- `FindAllMarkers` — TLX3 vs all other oncotypes (pan-oncotype context)
- `FindMarkers` — TLX3 vs TLX1 (closest comparator, controls for shared T-ALL/LIC background)

Volcano plots highlight genes with `p_val_adj < 0.05` and `|avg_log2FC| > 1`.

### Pathway enrichment
Both marker lists are explored with `clusterProfiler`:
- **ORA** (GO BP, KEGG) on significant DEGs — standard overrepresentation testing
- **GSEA** (GO BP, KEGG) on the full ranked gene list — preferred for scRNA-seq since it avoids threshold-dependent bias and captures directionality (`split = ".sign"`)

---

## Key findings (working hypotheses)

- TLX3 LIC are enriched relative to other oncotypes (see `thresholding/` frequency plots)
- All TLX patients carry activating mutations of NOTCH1. 
- No major global difference in proliferation score between TLX3 and other oncotypes
- TLX3 LIC show an elevated **ribosome biogenesis / translation signature**, suggestive of an anabolic, MYC/mTORC1-driven state rather than differential active cell-cycle progression 
- Within TLX3, LIC further stratify by subtype (Immature vs Cortical); signature and DEG comparisons between these groups suggest that **immature forms present the "high anabolism" profile.**

---

## Dependencies

```r
# Core
Seurat (v5, layer-based assays)
tidyverse (dplyr, ggplot2, purrr, tidyr)
patchwork

# Stats & visualization
ggpubr        # stat_compare_means
ggrepel       # volcano plot labels
ggh4x         # colored facet strips
gghighlight   # TLX1/TLX3 emphasis in line plots
gt            # summary tables
officer       # pptx export

# Enrichment
clusterProfiler
org.Hs.eg.db
enrichplot

# Color palettes
artyfarty / MetBrewer (art.brewer, med.brewer)
RColorBrewer
```

---

## Notes on object versions

This pipeline uses **Seurat v5** (layer-based assays: `Layers()`, not `@data`/`@counts` slots). Where SCTransform was *not* run upstream (e.g., LIC-subset DE testing), `PrepSCTFindMarkers` is skipped and `NormalizeData` is applied directly to the RNA assay.

---

## Reproducing a figure

Starting object is the integrated, SCT-normalized, blast-annotated `.rds` produced by `scProcessR-scipio`. Load it and proceed directly to oncotype annotation / signature scoring / plotting chunks in `2. LIC identification with composite signature and functional exploration.Rmd` without re-running QC or integration:

```r
norm.dataset.combined.sct <- readRDS("<path-from-scProcessR-scipio-output>/integrated.rds")
# proceed directly to oncotype annotation, LIC identification, signature scoring chunks
```