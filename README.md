# 2026 Xenium Gastric Cancer

Whole-slide 10x Xenium of a human gastric tumor (BS06-9313-8_Tumor), analyzed at
single-cell resolution and annotated by label transfer from a 9-dataset human GC
scRNA-seq reference. Two objectives:

1. Test whether the **invasive program (MP4)** is enriched in tumor cells of invasive
   vs non-invasive areas.
2. Characterize the **TME of the invasive area** (cell-type composition).

This is a **local** project (`~/WORKSPACE/2026_Xenium_GC`, not OneDrive-synced), a git repo.

## Pipelines

**R / Seurat** (R 4.5, Seurat 5) — `Rscripts/`
| Script | Purpose |
|--------|---------|
| `000_reference.R` | Build the scRNA reference: load 7 lineage subsets × 9 datasets, drop non-RNA assays, gene-filter (force-keep panel + MP4 genes), balance-downsample per dataset×celltype2, RPCA-integrate, UMAP model → `RDSfiles/scRNA-seq/ref_xenium_map.rds` |

**Python / scanpy** (conda env `xenium`) — `pyscripts/`
| Script | Purpose |
|--------|---------|
| `01_fetch_xenium_cells.py` | Retrieve cell-level Xenium from Zenodo 15164980 (range-extracted) → `data/BS06-9313-8_Tumor/` |
| `02_cells_he_overlay.py` | Load 696k cells → `data/processed/02_xenium_cells.h5ad`; overlay features/clusters on H&E; side-by-side plots → `plot/02_cells_he_overlay/` |

```bash
# R
Rscript Rscripts/000_reference.R
# Python
conda run -n xenium python pyscripts/02_cells_he_overlay.py --gene EPCAM
```

## Data

- `data/BS06-9313-8_Tumor/` — raw Xenium (READ-ONLY): `cell_feature_matrix/`, `cells.csv.gz`,
  boundaries, `alignment/matrix.csv`, H&E `.svs`. 696,314 cells × 377 genes, 0.2125 µm/px.
- `data/invasive_program.txt` — MP4 invasive-program (50 genes; only 5 in the Xenium panel).
- `RDSfiles/scRNA-seq/ref_xenium_map.rds` — RPCA-integrated reference (`celltype1`/`celltype2`,
  `MP4_resid`/`MP4_resid_q`).
- Atlas source objects (external): `~/WORKSPACE/2026_human_GC_Atlas/RDSfiles/`.

Large data (`data/BS06-9313-8_Tumor/`, `*.svs`, `*.h5ad`, `RDSfiles/**/*.rds`) is git-ignored.

## Next steps
- `001_*`: Seurat label transfer (celltype1/2) to Xenium + panel-restricted CV for granularity.
- MP4 state transfer / imputation for the invasive-program enrichment test.
- QuPath ROI of invasive vs non-invasive areas on the H&E → cell-level region labels.

See `CLAUDE.md` for conventions and `config/data_paths.md` for paths.
