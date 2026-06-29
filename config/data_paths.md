# Data paths

All paths are inside this project (`~/WORKSPACE/2026_Xenium_GC`, local / not OneDrive-synced).

## Cell-level Xenium — `data/BS06-9313-8_Tumor/`
- Source: Zenodo 15164980 — "Gastric cancer Xenium sample BS06-9313-8_Tumor" (Hwang Lab).
  - https://doi.org/10.5281/zenodo.15164980
- Retrieved by `pyscripts/01_fetch_xenium_cells.py` (cell files range-extracted from the 30 GB
  zip; H&E `.svs` downloaded whole). See `MANIFEST.txt` in that folder for sizes + md5.
- Key files: `cell_feature_matrix/`, `cells.csv.gz` (centroids), `cell_boundaries.parquet`,
  `nucleus_boundaries.parquet`, `analysis/clustering/.../clusters.csv`, `gene_panel.json`,
  `experiment.xenium`, `alignment/matrix.csv`, `BS06-9313-8_Tumor__2.svs`.
- 696,314 cells; pixel_size = 0.2125 µm/px; panel = Xenium Human Multi-Tissue & Cancer.

## Coordinate frames
- Cell centroids in `cells.csv.gz` are microns in the Xenium frame (÷0.2125 → Xenium px).
- `alignment/matrix.csv` (3×3 affine) maps H&E_px → Xenium_px; invert to overlay cells on H&E:
  `he_px = inv(M) @ [x_µm/0.2125, y_µm/0.2125, 1]` (verified 100% in-bounds).
- H&E `.svs` full-res = 95616×39086 px @ ~0.252 µm/px (24.1×9.85 mm); pyramidal (read with tifffile).

## scRNA-seq reference
- Built reference: `RDSfiles/scRNA-seq/ref_xenium_map.rds` (by `Rscripts/000_reference.R`).
- Source atlas objects (external, not in repo): `~/WORKSPACE/2026_human_GC_Atlas/RDSfiles/`
  (`seu_203_tum_combined.RDS`, `seu_111_fibro_tumor.RDS`, …, `seu_151_b_plasma_tumor.RDS`).
- Invasive program: `data/invasive_program.txt` (MP4, 50 genes). Labels in reference:
  `MP4_resid_q` (`MP4_4` = high … `MP4_1_2` = low).
