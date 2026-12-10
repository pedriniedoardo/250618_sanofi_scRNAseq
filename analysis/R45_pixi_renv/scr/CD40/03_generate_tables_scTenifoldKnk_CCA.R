# AIM ---------------------------------------------------------------------
# generate the count matrix needed to run scTenifoldKnk
# simulate the KO of CD40 or CD40LG in the brain IMM dataset (Absinta, all20_immune)
# cell selection: CCA = only the cells from chronic active lesions (pathology == "c_chronic_active")
# adapted from scr/test/00_generate_tables.R and scr/test/IMMUNE_data_processing_local.R
# run from the project root (analysis/R45_pixi_renv)

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(Matrix)

# parameters --------------------------------------------------------------
GOI <- c("CD40","CD40LG")
subset_id <- "CCA"
# keep the genes expressed in at least this number of cells (GOI are always kept)
min_cells <- 4

# read in the data --------------------------------------------------------
scobj_IMM <- readRDS("../../data/data/all20_immune.rds") %>%
  UpdateSeuratObject()

DimPlot(scobj_IMM,raster = T,group.by = "seurat_clusters",label = T)

# wrangling ---------------------------------------------------------------
# extract the metadata
meta_IMM <- scobj_IMM@meta.data %>%
  rownames_to_column("barcode")

# cells in each pathology class
meta_IMM %>%
  group_by(pathology,disease) %>%
  summarise(n = n())

# select the cells to use for the simulation
id_barcodes <- meta_IMM %>%
  filter(pathology == "c_chronic_active") %>%
  pull(barcode)

# Ensure the barcodes are present in the Seurat object
valid_barcodes <- intersect(id_barcodes, colnames(scobj_IMM))
length(valid_barcodes)

# summarise the selection
meta_IMM %>%
  filter(barcode %in% valid_barcodes) %>%
  group_by(seurat_clusters) %>%
  summarise(n = n()) %>%
  print(n = 50)

# check the location of the barcodes
scobj_IMM$test <- colnames(scobj_IMM) %in% valid_barcodes
DimPlot(scobj_IMM,split.by = "test",raster = T)

# extract the raw counts --------------------------------------------------
raw_data <- LayerData(object = scobj_IMM,
                      assay = "RNA",
                      layer = "counts")[, valid_barcodes, drop = FALSE]
dim(raw_data)

# verify the presence of the GOI
GOI %in% rownames(raw_data)
# total counts, number and percentage of positive cells for the GOI
rowSums(raw_data)[GOI]
rowSums(raw_data > 0)[GOI]
round(100 * rowMeans(raw_data > 0)[GOI], 2)

# trim the genes to reduce the computation --------------------------------
# the genes are expressed in how many cells
data.frame(x = rowSums(raw_data > 0)) %>%
  ggplot(aes(x=x))+geom_histogram()+scale_x_continuous(trans = "log1p",breaks = c(0,1,2,5,10,20,50,100,200,500,1000, 5000))+theme_bw()

id_gene_trimming <- rowSums(raw_data > 0) >= min_cells
# make sure to include the GOI
id_gene_trimming[GOI] <- TRUE
sum(id_gene_trimming)

# save the object for the simulation --------------------------------------
raw_data_trim <- raw_data[id_gene_trimming,]
dim(raw_data_trim)

# keep it as a sparse matrix (much faster/lighter than the tsv for a large dataset)
saveRDS(raw_data_trim,file = "../../out/R45_pixi_renv/object/03_IMM_CCA_raw_data_scTenifoldKnk.rds")
