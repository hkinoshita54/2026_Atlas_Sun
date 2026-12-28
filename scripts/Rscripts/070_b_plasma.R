# myeloid cells
# 2026-12-28
# Setting up ----

## Make directories
analysis_step <- "070_b_plasma"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
fp_path <- file.path(plot_path, "feature_plot")
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path, fp_path))

## load packages
library(tidyverse)
library(Seurat)
source("scripts/Rscripts/helpers/theme_panel.R")

# Clustering  ----
seu <- readRDS("out_data/RDSfiles/seu_020_all.RDS")
seu <- subset(seu, subset = celltype1 %in% c("Plasma", "Bcell"))

# w/ harmony per patient
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$patient)
seu <- NormalizeData(seu) %>% FindVariableFeatures(nfeatures = 4000)
hvg <- VariableFeatures(seu)
seu <- ScaleData(seu, features = hvg, vars.to.regress = c("S.Score", "G2M.Score"))

npcs <- 50
seu <- RunPCA(seu, npcs = npcs)
set.seed(123)
seu <- IntegrateLayers(
  object = seu, method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony")
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)

DimPlot(seu, cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 4) &
  theme_panel() & NoAxes() & labs(title = "seurat_clusters") &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 3))
ggsave("cluster.pdf", path = plot_path, width = 40, height = 30, units = "mm")

# Check markers ----
seu <- JoinLayers(seu)
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 20) %>%
  ungroup() -> top20
write_csv(top20, file = file.path(res_path, "top20_markers.csv"))

## feature plots
features <- c(
  "MKI67", "TOP2A", "MUC5AC", "TFF1", "MUC6", "PGA4", "ATP4B", "CHGA", "TRPM5", 
  "TFF3", "CEACAM5","CEACAM6", "MSLN",
  "JCHAIN", "CD79A", "CD3D", "CD3E", "TYROBP","S100A9", "C1QC", 
  "DCN", "PDGFRA", "COL1A1", "PECAM1", "VWF", "PLVAP", "SOX10", "S100B",
  "HBA1", "HBA2", "HBB"
)
purrr::walk(features, \(x) {
  save_fp(x, seu = seu, path = fp_path, pt.size = 4)
})

# add the paper's epithelial cell annotation just for reference ----
meta_b_plasma <- read_delim("data/Bcell/meta_data.tsv")
meta_b_plasma <- meta_b_plasma %>% dplyr::select(cell = ...1, orig.anno2 = B_cluster)
stopifnot(!anyDuplicated(meta_b_plasma$cell))    # check uniqueness of cell names
seu$orig.anno2 <- meta_b_plasma$orig.anno2[match(colnames(seu), meta_b_plasma$cell)] # add original annotation

## check annotation
table(seu$orig.anno2, useNA = "always")
table(seu$seurat_clusters, seu$orig.anno2, useNA = "ifany")

DimPlot(seu, group.by = "orig.anno2", cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 4) &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 2)) &
  theme_panel() & NoAxes()
ggsave("orig.anno2.pdf", path = plot_path, width = 60, height = 30, units = "mm")

# remove contamination ----
seu <- subset(seu, subset = seurat_clusters %in% c(5,6,12), invert = TRUE) # remove obvious contamination

DimPlot(seu, cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 4) &
  theme_panel() & NoAxes() & labs(title = "seurat_clusters") &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 3))
ggsave("cluster2.pdf", path = plot_path, width = 40, height = 30, units = "mm")

# save RDS ----
seu[["RNA"]]$scale.data <- NULL
seu[["RNA"]]$data <- NULL
seu$RNA_snn_res.0.5 <- NULL
saveRDS(seu, file = "out_data/RDSfiles/seu_070_b_plasma.RDS")
