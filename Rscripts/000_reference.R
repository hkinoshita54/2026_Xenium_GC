# 2026-06-28
# Create Seurat object as reference for Xenium

# Settings ----
## Make directories
wd <- getwd()
ws <- "/Users/hiroto/WORKSPACE"

analysis_step <- "000_reference"

plot_path <- file.path(wd, "plot", analysis_step)
res_path <- file.path(wd, "result", analysis_step)
fp_path <- file.path(wd, "plot", analysis_step, "feature_plot")
fs::dir_create(c(plot_path, res_path, fp_path))

## load packages
library(tidyverse)
library(Seurat)
source(file.path(ws, "common_Rscripts/helpers.R"))

# Parameters ----
min_cells_gene <- 10          # keep genes detected in >= this many cells
batch_col      <- "dataset"   # integration batch unit (9 studies); alt: "sample"
n_per_group    <- 300         # max cells per (dataset x celltype2) per subset
n_pcs          <- 30
set.seed(1)

options(future.globals.maxSize = 24 * 1024^3)  # 24 GiB

atlas    <- file.path(ws, "2026_human_GC_Atlas/RDSfiles")
xen_dir  <- file.path(wd, "data/BS06-9313-8_Tumor")

# Load + downsample each subset, then merge ----
files <- c(
  "seu_203_tum_combined.RDS",
  "seu_111_fibro_tumor.RDS",
  "seu_121_ec_tumor.RDS",
  "seu_122_myocytes_tumor.RDS",
  "seu_131_mye_tumor.RDS",
  "seu_141_t_nk_tumor.RDS",
  "seu_151_b_plasma_tumor.RDS"
)

downsample_subset <- function(path, n) {
  o <- readRDS(path)
  DefaultAssay(o) <- "RNA"
  for (a in setdiff(Assays(o), "RNA")) o[[a]] <- NULL
  o <- JoinLayers(o)
  md <- o@meta.data; md$.cell <- rownames(md)
  keep <- md %>%
    dplyr::filter(!is.na(celltype2)) %>%
    dplyr::group_by(dataset, celltype2) %>%
    dplyr::slice_sample(n = n) %>%
    dplyr::pull(.cell)
  subset(o, cells = keep)
}

ds_list <- list()
ct2_levels <- character(0)
for (f in files) {
  o <- downsample_subset(file.path(atlas, f), n_per_group)
  lv <- if (is.factor(o$celltype2)) levels(o$celltype2) else sort(unique(as.character(o$celltype2)))
  ct2_levels <- c(ct2_levels, lv)
  ds_list[[f]] <- o
  cat("downsampled", f, "->", ncol(o), "cells\n")
  rm(o); gc()
}

seu <- merge(ds_list[[1]], ds_list[-1])
rm(ds_list); gc()
seu <- JoinLayers(seu)
seu@meta.data <- mutate_if(seu@meta.data, is.character, as.factor)

## Backfill celltype1 from celltype2
seu$celltype1 <- as.character(seu$celltype1)
ct_map <- seu@meta.data %>%
  dplyr::filter(!is.na(celltype1)) %>%
  dplyr::count(celltype2, celltype1, name = "n") %>%
  dplyr::group_by(celltype2) %>%
  dplyr::slice_max(n, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()
na1 <- is.na(seu$celltype1)
seu$celltype1[na1] <- as.character(ct_map$celltype1)[
  match(as.character(seu$celltype2)[na1], as.character(ct_map$celltype2))]
cat("backfilled celltype1:", sum(na1), "cells; remaining NA:", sum(is.na(seu$celltype1)), "\n")

seu$celltype1 <- factor(seu$celltype1,
                        levels = c("Epi", "Fibro", "EC", "Myo", "Mye", "T_NK", "Bcell", "Plasma"))
seu$celltype2 <- factor(seu$celltype2, levels = unique(ct2_levels))
cat("merged downsampled reference:", ncol(seu), "cells x", nrow(seu), "genes\n")

# Gene filter ----
# Keep genes detected in >= min_cells_gene cells, but always retain the 377 Xenium
# panel + MP4 invasive-program genes so mapping & program-scoring stay possible.
feat <- read.delim(gzfile(file.path(xen_dir, "cell_feature_matrix/features.tsv.gz")),
                   header = FALSE)
panel_genes <- feat$V2[feat$V3 == "Gene Expression"]
prog_genes  <- readLines(file.path(wd, "data/invasive_program.txt"))
prog_genes  <- trimws(prog_genes); prog_genes <- prog_genes[prog_genes != ""]
force_keep  <- union(panel_genes, prog_genes)
cat("panel genes:", length(panel_genes), "| MP4 genes:", length(prog_genes),
    "| in reference:", sum(force_keep %in% rownames(seu)), "\n")

cnts <- GetAssayData(seu, assay = "RNA", layer = "counts")
n_expr <- Matrix::rowSums(cnts > 0)
keep_genes <- union(rownames(seu)[n_expr >= min_cells_gene],
                    intersect(force_keep, rownames(seu)))
cat("genes:", nrow(seu), "->", length(keep_genes), "after filter\n")
ref <- subset(seu, features = keep_genes)
rm(seu, cnts); gc()

# Integrate across datasets (RPCA) -> UMAP model ----
ref[["RNA"]] <- split(ref[["RNA"]], f = ref@meta.data[[batch_col]])
ref <- NormalizeData(ref)
ref <- FindVariableFeatures(ref, nfeatures = 2000)
ref <- ScaleData(ref)
ref <- RunPCA(ref, npcs = n_pcs)
ref <- IntegrateLayers(ref, method = RPCAIntegration,
                       orig.reduction = "pca", new.reduction = "integrated.rpca",
                       verbose = FALSE)
ref[["RNA"]] <- JoinLayers(ref[["RNA"]])
ref <- FindNeighbors(ref, reduction = "integrated.rpca", dims = 1:n_pcs)
ref <- RunUMAP(ref, reduction = "integrated.rpca", dims = 1:n_pcs,
               return.model = TRUE)

# Save reference + QC plots ----
fs::dir_create(file.path(wd, "RDSfiles/scRNA-seq"))
saveRDS(ref, file.path(wd, "RDSfiles/scRNA-seq/ref_xenium_map.rds"))
write.csv(as.data.frame(table(ref$dataset, ref$celltype2)),
          file.path(res_path, "ref_cells_per_dataset_celltype2.csv"), row.names = FALSE)

p1 <- DimPlot(ref, group.by = "celltype1", label = TRUE, raster = FALSE) + theme_panel()
p2 <- DimPlot(ref, group.by = "dataset", raster = FALSE) + theme_panel()
ggsave(file.path(plot_path, "ref_umap_celltype1.png"), p1, width = 7, height = 6, dpi = 200)
ggsave(file.path(plot_path, "ref_umap_dataset.png"),   p2, width = 7, height = 6, dpi = 200)
cat("Reference saved:", ncol(ref), "cells x", nrow(ref), "genes\n")
