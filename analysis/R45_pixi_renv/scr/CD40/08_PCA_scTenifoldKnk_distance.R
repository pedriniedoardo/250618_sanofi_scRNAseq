# AIM ---------------------------------------------------------------------
# PCA of the scTenifoldKnk gene distances across the simulated KOs (CD40, CD40LG)
# adapted from the ECFC PCA script (mixOmics::pca replaced with stats::prcomp, same centering/scaling)
# - the CCA and ALL cell selections are analysed separately (different gene universes)
# - IMM_CCA_KO_CD40LG is excluded: the distances are at the numerical noise level (max ~3e-15 vs 1e-5 - 3e-6 in the other runs,
#   CD40LG itself ~1e-16, not the top gene), as done in 06_run_scTenifoldKnk_GSEA.R and 07_run_scTenifoldKnk_enrichR.R
#   consequence: CCA has only the KO CD40 (+ CTRL), so the per-dataset PCA and the CD40 vs CD40LG scatter are done for ALL only
# - an "untouched" control (CTRL) is simulated by setting all the distances to 0
# run from the project root (analysis/R45_pixi_renv):
# pixi run Rscript scr/CD40/08_PCA_scTenifoldKnk_distance.R

# libraries ---------------------------------------------------------------
library(tidyverse)
library(ComplexHeatmap)
library(circlize)

# parameters --------------------------------------------------------------
GOI <- c("CD40","CD40LG")
SUBSETS <- c("CCA","ALL")

# one run per cell selection and KO gene, e.g. IMM_CCA_KO_CD40
df_runs <- expand_grid(subset_id = SUBSETS, gene = GOI) %>%
  mutate(run_id = paste0("IMM_",subset_id,"_KO_",gene)) %>%
  filter(!run_id %in% c("IMM_CCA_KO_CD40LG"))
# cell selections with at least 2 KOs (needed for the per-dataset PCA and the scatter)
SUBSETS_PCA <- df_runs %>% count(subset_id) %>% filter(n >= 2) %>% pull(subset_id)
dir_obj <- "../../out/R45_pixi_renv/object/"
dir_plot <- "../../out/R45_pixi_renv/plot/"

# functions ---------------------------------------------------------------
# read the distances of the requested runs and join them by gene
# returns a gene x run table (only the genes shared by all the runs)
# subset_ids <- "ALL"
# run <- "IMM_ALL_KO_CD40"
read_distance <- function(subset_ids){
  runs <- df_runs %>% filter(subset_id %in% subset_ids)
  
  map(runs$run_id, function(run){
    file <- paste0(dir_obj,"04_out_scTenifoldKnk_",run,".rds")
    if(!file.exists(file)){
      message("missing output for ",run,": ",file)
      return(NULL)
    }
    readRDS(file)$diffRegulation %>%
      select(gene, distance) %>%
      setNames(c("gene", run %>% str_remove("^IMM_")))
  }) %>%
    compact() %>%
    reduce(inner_join, by = "gene")
}

# samples (rows) x genes (columns) matrix of the distances, optionally with the simulated CTRL (all 0)
# the genes with zero variance across the samples are removed (needed for scale = TRUE)
# add_ctrl <- T
# ctrl_name <- "CTRL"
make_matrix <- function(df_dist, add_ctrl = TRUE, ctrl_name = "CTRL"){
  if(add_ctrl){
    df_dist[[ctrl_name]] <- 0
  }
  mat <- t(df_dist %>% column_to_rownames("gene"))
  keep <- apply(mat, 2, sd) > 0
  message(sum(!keep)," genes with zero variance removed, ",sum(keep)," genes used")
  mat[, keep, drop = FALSE]
}

# euclidean distance between the samples on the scaled matrix (same as the distance on all the PCs)
# returns the full sample x sample matrix
# add_ctrl <- T
# ctrl_name <- "CTRL"
run_dist <- function(df_dist, add_ctrl = TRUE, ctrl_name = "CTRL"){
  mat <- make_matrix(df_dist, add_ctrl, ctrl_name)
  as.matrix(dist(scale(mat)))
}

# heatmap of the sample x sample distances (ComplexHeatmap), returns the Heatmap object
# the distance values are written in the cells
# title <- "test"
plot_dist_heatmap <- function(d, title){
  col_fun <- circlize::colorRamp2(c(0, max(d)), c("white", "red"))
  ht <- Heatmap(d,
                name = "distance",
                col = col_fun,
                column_title = title,
                cluster_rows = FALSE,
                cluster_columns = FALSE,
                rect_gp = gpar(col = "white"),
                cell_fun = function(j, i, x, y, w, h, fill){
                  grid.text(sprintf("%.1f", d[i, j]), x, y, gp = gpar(fontsize = 8))
                })
  ht
}

# single column heatmap: distance of each sample vs the CTRL (ordered by distance), returns the Heatmap object
# title <- "test"
plot_dist_ctrl <- function(d, ctrl_name, title){
  m <- d[, ctrl_name, drop = FALSE]
  m <- m[order(m[, 1],decreasing = T), , drop = FALSE]
  col_fun <- circlize::colorRamp2(c(0, max(m)), c("white", "red"))
  ht <- Heatmap(m,
                name = "distance",
                col = col_fun,
                column_title = title,
                cluster_rows = FALSE,
                cluster_columns = FALSE,
                rect_gp = gpar(col = "white"),
                cell_fun = function(j, i, x, y, w, h, fill){
                  grid.text(sprintf("%.1f", m[i, j]), x, y, gp = gpar(fontsize = 8))
                })
  ht
}

# PCA on the samples (rows) x genes (columns) matrix
# add_ctrl = TRUE adds the untouched sample with distance 0 for all the genes
# ctrl_name is the label of the added sample (e.g. "ALL_CTRL" to tell which cell selection it simulates)
# add_ctrl <- T
# ctrl_name <- "CTRL"
run_pca <- function(df_dist, add_ctrl = TRUE, ctrl_name = "CTRL"){
  mat <- make_matrix(df_dist, add_ctrl, ctrl_name)
  pca <- prcomp(mat, center = TRUE, scale. = TRUE)

  var_exp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  df_pca <- pca$x %>%
    data.frame() %>%
    rownames_to_column("sample") %>%
    mutate(subset_id = str_extract(sample, pattern = "CCA|ALL") %>% replace_na("none"),
           KO = str_extract(sample, pattern = "CD40LG|CD40|CTRL"),
           # flag the simulated untouched sample
           is_ctrl = sample == ctrl_name & add_ctrl)
  list(df = df_pca, var = var_exp)
}

plot_pca <- function(res, title){
  res$df %>%
    ggplot(aes(x = PC1, y = PC2, col = KO, shape = subset_id)) +
    geom_point(size = 5) +
    # ring around the simulated CTRL sample (all distances set to 0)
    # geom_point(data = . %>% filter(is_ctrl), size = 8, shape = 1, col = "black", show.legend = FALSE) +
    ggrepel::geom_text_repel(aes(label = sample), size = 3, show.legend = FALSE) +
    labs(title = title,
         x = paste0("PC1 (",round(res$var[1],1),"%)"),
         y = paste0("PC2 (",round(res$var[2],1),"%)")) +
    theme_bw()
}

# PCA per cell selection (KO CD40 and KO CD40LG + CTRL) --------------------
# with 2 KOs + CTRL there are only 3 samples, so only 2 PCs exist
# subset_id <- "ALL"
walk(SUBSETS_PCA, function(subset_id){
  print(subset_id)
  df_dist <- read_distance(subset_id)
  print(dim(df_dist))

  res <- run_pca(df_dist, add_ctrl = TRUE, ctrl_name = paste0(subset_id,"_CTRL"))
  print(res$var)

  plot_pca(res, paste0("PCA distances - ",subset_id," (CTRL = 0)"))
  ggsave(paste0(dir_plot,"08_PCA_distance_scTenifoldKnk_",subset_id,"_zero.pdf"), width = 5, height = 4)

  # distances between the samples (full matrix and vs CTRL only)
  ctrl_name <- paste0(subset_id,"_CTRL")
  d <- run_dist(df_dist, add_ctrl = TRUE, ctrl_name = ctrl_name)
  print(round(d,2))
  ht_dist <- plot_dist_heatmap(d, paste0("Sample distances - ",subset_id))
  pdf(paste0(dir_plot,"08_heatmap_distance_scTenifoldKnk_",subset_id,"_zero.pdf"), width = 5, height = 4.5)
  draw(ht_dist)
  dev.off()

  ht_ctrl <- plot_dist_ctrl(d, ctrl_name, paste0("Distance vs ",ctrl_name))
  pdf(paste0(dir_plot,"08_heatmap_distance_vs_ctrl_scTenifoldKnk_",subset_id,".pdf"), width = 3.5, height = 3.5)
  draw(ht_ctrl)
  dev.off()
})

# gene-level agreement between the KOs ------------------------------------
# the PCA on 3-4 samples is mostly a summary of this: do the two KOs perturb the same genes?
walk(SUBSETS_PCA, function(subset_id){
  df_dist <- read_distance(subset_id)
  cor_sp <- cor(df_dist[[paste0(subset_id,"_KO_CD40")]], df_dist[[paste0(subset_id,"_KO_CD40LG")]], method = "spearman")

  df_dist %>%
    ggplot(aes(x = .data[[paste0(subset_id,"_KO_CD40")]], y = .data[[paste0(subset_id,"_KO_CD40LG")]])) +
    geom_point(alpha = 0.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", col = "red") +
    labs(title = paste0(subset_id," distance, Spearman = ",round(cor_sp,2))) +
    theme_bw()
  ggsave(paste0(dir_plot,"08_scatter_distance_scTenifoldKnk_",subset_id,".pdf"), width = 5, height = 5)
})
