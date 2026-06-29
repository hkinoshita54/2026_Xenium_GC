# CLAUDE.md

## Project

Xenium whole-slide gastric-cancer analysis + an scRNA-seq reference (human GC atlas)
for label transfer / invasive-program (MP4) analysis. This project lives **locally**
at `~/WORKSPACE/2026_Xenium_GC` (NOT OneDrive-synced) and is a **git repo**.

Two languages:
- **R / Seurat** (R 4.5, Seurat 5) — reference building, label transfer. Scripts in `Rscripts/`.
- **Python / scanpy** — Xenium cell loading, H&E overlays. Scripts in `pyscripts/`; run in
  the conda env **`xenium`** (`conda activate xenium`).

Priorities: 1) reproducibility, 2) safety, 3) never modify raw data, 4) never modify the
base/system environment.

## Layout

```
Rscripts/        R analysis scripts (000_reference.R, ...)
pyscripts/       Python analysis scripts (01_fetch_xenium_cells.py, 02_cells_he_overlay.py)
data/
  BS06-9313-8_Tumor/    raw 10x Xenium output (READ-ONLY) + H&E .svs
  invasive_program.txt  MP4 invasive-program gene list (50 genes)
  processed/            derived data (e.g. 02_xenium_cells.h5ad)
RDSfiles/        R objects (scRNA-seq/ref_xenium_map.rds, ...)
plot/            figures, one subdir per analysis step
result/          tables + logs/
config/          data_paths.md and other config
environment/     conda env exports (environment.yml, explicit-spec.txt)
```

External (not in this repo): scRNA atlas source objects at
`~/WORKSPACE/2026_human_GC_Atlas/RDSfiles/`.

## Rules

1. **Raw data is read-only**: never edit/overwrite/delete anything in
   `data/BS06-9313-8_Tumor/` or the atlas RDS files. Write derived data to
   `data/processed/`, `RDSfiles/`, `plot/`, `result/`.
2. **All analysis as scripts** (`Rscripts/` or `pyscripts/`) — no unsaved one-off steps.
   Each script states purpose, inputs, outputs, params, and how to run it.
3. Before overwriting an existing processed file/result, create a timestamped variant
   (e.g. `20260629_153000_...`) or ask.
4. **Environment safety**: use conda env `xenium` for Python; do not install into `base`,
   do not use `sudo`, do not edit shell rc files. After changing the Python env, re-export:
   `conda env export --no-builds > environment/environment.yml` and
   `conda list --explicit > environment/explicit-spec.txt`.
5. **git**: large data is git-ignored (`data/BS06-9313-8_Tumor/`, `*.svs`, `*.h5ad`,
   `RDSfiles/**/*.rds`). Don't commit large binaries. Commit/push only when asked.
6. Use relative paths from the project root (`getwd()` in R; `Path(__file__).parents[1]`
   in Python). Ask before destructive actions.

## Key facts

- Xenium: 696,314 cells × 377 genes (Human Multi-Tissue & Cancer panel), `pixel_size = 0.2125 µm/px`.
- H&E↔cell registration: `he_px = inv(M) @ [x_µm/0.2125, y_µm/0.2125, 1]`, `M` = `data/BS06-9313-8_Tumor/alignment/matrix.csv`.
- Reference: `RDSfiles/scRNA-seq/ref_xenium_map.rds` — 9 GC datasets, RPCA-integrated,
  `celltype1`/`celltype2` labels, MP4 (`MP4_resid`, `MP4_resid_q`) invasive-program scores.
- Invasive program (MP4) overlap with Xenium panel is only 5/50 genes → score via
  reference label transfer / imputation, not directly in Xenium.
