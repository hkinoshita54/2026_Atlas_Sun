# 2026-12-26

# Setting up ----

## Make directories
## Make directories
analysis_step <- "010_QC"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
fp_path <- file.path(plot_path, "feature_plot")
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path, fp_path))

## load packages
library(tidyverse)
library(openxlsx2)
library(Seurat)
source("scripts/Rscripts/helpers/harmonize_symbols.R")

# load all cell matrix and annotations (OMIX001073-20-03/04) ----

## 'annotation' from OMIX
meta <- read_delim("data/all/meta_data.tsv") %>% as.data.frame()
str(meta)
table(meta$batch, meta$patient, meta$tissue)

## suppl. table of the paper
wb <- wb_load("data/41467_2022_32627_MOESM4_ESM.xlsx") 
wb$sheet_names
df <- wb_to_df(wb, sheet = "Discovery cohort ")
names(df)
df <- df %>% dplyr::select(
  patient = `Patient ID`,
  Lauren = `Lauren's Classification`
)
stopifnot(identical(sort(df$patient), sort(unique(meta$patient))))

### add Lauren to meta
meta <- meta %>% left_join(df, by = "patient")

## read in matrix
cts <- Read10X("data/all")
head(cts)
### Deposited matrix contains log2-transformed normalized
### expression values rather than raw UMI counts.

## referring to their code, doing our best to recover raw counts
cts_recov <- cts
cts_recov@x <- 2^cts@x - 1

## recover counts based on each cell's reported library size
libsize <- setNames(meta$n_counts, meta$...1)
libsize <- libsize[colnames(cts)]
cts_recov <- t(t(cts_recov) *
                 (libsize / colSums(cts_recov)))
cts_raw <- cts_recov
cts_raw@x <- round(cts_recov@x)
cts_raw <- Matrix::drop0(cts_raw)

summary(colSums(cts_raw) / libsize)
summary(abs(cts_recov@x - round(cts_recov@x)))

## create seurat object
meta <- column_to_rownames(meta, var = "...1")
meta <- meta[colnames(cts_raw), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(cts_raw)))

seu_all <- CreateSeuratObject(counts = cts_raw, meta.data = meta, min.cells = 0, min.features = 200)
seu <- subset(seu_all, tissue == "Blood", invert = TRUE) # remove blood samples

# DoubletFinder ----
seu_raw <- seu
seu_list <- SplitObject(seu, split.by = "batch")
source("scripts/Rscripts/helpers/DoubletFinder.R")

## Transfer DoubletFinder classifications
seu <- seu_raw
seu$doublet_finder <- NA_character_

for (sn in names(seu_list)) {
  cells <- colnames(seu_list[[sn]])
  seu$doublet_finder[cells] <- as.character(seu_list[[sn]]$doublet_finder)
}

# organize meta data ----
seu$dataset <- "OMIX001073"
str(seu[[]])
seu@meta.data <- seu@meta.data |> select(
  orig.ident = batch,
  nCount_RNA,
  nFeature_RNA,
  dataset,
  sample = batch,
  n_counts,
  n_genes,
  patient,
  tissue_type = tissue,
  orig.anno = cluster,
  Lauren,
  doublet_finder
)
seu@meta.data <- mutate_if(seu@meta.data, is.character, as.factor)
seu$tissue_type <- fct_recode(seu$tissue_type, N = "Paratumor", T = "Tumor")
seu$Lauren <- fct_relevel(seu$Lauren, "Intestinal")
str(seu[[]])

# QC ----
Idents(seu) <- "orig.ident"
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0) & 
  theme_classic(base_size = 6) & NoLegend() &
  labs(x = NULL, y = NULL) &
  theme(axis.title.y = element_text(angle = 90), axis.text.x = element_text(angle = 90))
ggsave("QC_vln_unfil.pdf", path = plot_path, width = 150, height = 35, units = "mm")

# Filter ----
seu_unfilt <- seu
table(seu$orig.ident, seu$doublet_finder, useNA = "ifany")
seu <- seu[, is.na(seu$doublet_finder) | seu$doublet_finder == "Singlet"]
seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt < 25)

VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0) & 
  theme_classic(base_size = 6) & NoLegend() &
  labs(x = NULL, y = NULL) &
  theme(axis.title.y = element_text(angle = 90), axis.text.x = element_text(angle = 90))
ggsave("QC_vln_filt.pdf", path = plot_path, width = 150, height = 35, units = "mm")

# harmonize symbols ----
seu <- JoinLayers(seu)
seu <- harmonize_symbols(seu)
write_csv(seu@misc$symbol_mapping, file.path(res_path, "HGNC_mapping.csv"))
write_csv(seu@misc$symbol_issues, file.path(res_path, "HGNC_issues.csv"))

# Save filtered object ----
saveRDS(seu, "out_data/RDSfiles/seu_010_filt.RDS")
