# AIM ---------------------------------------------------------------------
# GSEA on the output of the simulated KO of CD40 and CD40LG in the brain IMM dataset
# genes are ranked by the scTenifoldKnk distance (scoreType = "pos")
# adapted from scr/test/test_run_IMMUNE_GSEA_{HALLMARK,KEGG,REACTOME}_BTK.R (one script, loop over KO genes and collections)

# libraries ---------------------------------------------------------------
library(tidyverse)
library(fgsea)
library(msigdbr)
library(ggrepel)
library(patchwork)

# parameters --------------------------------------------------------------
GOI <- c("CD40","CD40LG")
SUBSETS <- c("CCA","ALL")
# one run per cell selection and KO gene, e.g. IMM_CCA_KO_CD40
df_runs <- expand_grid(subset_id = SUBSETS, gene = GOI) %>%
  mutate(run = paste0("IMM_",subset_id,"_KO_",gene)) %>%
  # remove the IMM_CCA_KO_CD40LG: the distances are at the numerical noise level (max ~3e-15 vs 1e-5 - 3e-6 in the other runs,
  # CD40LG itself ~1e-16, not the top gene), so the ranking and the p.adj (relative to the mean distance) are not informative
  filter(!run %in% c("IMM_CCA_KO_CD40LG"))
RUNS <- setNames(df_runs$gene, df_runs$run)

# msigdbr >= 10 renamed category/subcategory into collection/subcollection, and KEGG into KEGG_LEGACY
new_msigdbr <- packageVersion("msigdbr") >= "10.0.0"
get_sets <- function(collection, subcollection = NULL){
  if(new_msigdbr){
    msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection)
  } else {
    msigdbr(species = "Homo sapiens", category = collection, subcategory = subcollection)
  }
}

# the gene names are human gene symbols
list_gene_sets <- list(
  HALLMARK = get_sets("H"),
  KEGG = get_sets("C2", if(new_msigdbr) "CP:KEGG_LEGACY" else "CP:KEGG"),
  REACTOME = get_sets("C2", "CP:REACTOME")
)

# format in order to be accepted by GSEA
list_pathways <- lapply(list_gene_sets, function(x){
  split(x = x$gene_symbol, f = x$gs_name)
})
lapply(list_pathways, length)

# read in the scTenifoldKnk output ----------------------------------------
list_ranks <- lapply(names(RUNS), function(run){
  file <- paste0("../../out/R45_pixi_renv/object/04_out_scTenifoldKnk_",run,".rds")
  if(!file.exists(file)){
    message("missing output for ",run,": ",file)
    return(NULL)
  }
  full_df <- readRDS(file)$diffRegulation

  # use the distance to create the ranked list of genes
  x <- full_df %>%
    filter(!is.na(gene)) %>%
    filter(!is.infinite(FC)) %>%
    drop_na(FC) %>%
    # average in case of duplicated genenames
    group_by(gene) %>%
    summarise(avg_distance = mean(distance))

  setNames(x$avg_distance, x$gene)
}) %>%
  setNames(names(RUNS)) %>%
  compact()

glimpse(list_ranks)
lapply(list_ranks, function(x) head(sort(x,decreasing = T)))

# RUN GSEA ----------------------------------------------------------------
# run<- "IMM_CCA_KO_CD40"
# coll <- "HALLMARK"
walk(names(list_ranks), function(run){
  walk(names(list_pathways), function(coll){
    print(paste0("GSEA ",run," - ",coll))
    pathways <- list_pathways[[coll]]
    ranks <- list_ranks[[run]]
    prefix <- paste0(run,"_",coll)

    # scoreType = "pos" (one-sided test): the ranking metric is the distance, a non-negative magnitude without direction.
    # Only the enrichment among the most perturbed genes (top of the list) is meaningful, the bottom means "barely perturbed",
    # not "down-regulated". For the same reason the NES does not indicate up- or down-regulation.
    set.seed(55)
    res <- fgsea(pathways, ranks, minSize=1, maxSize=500, scoreType="pos") %>%
      arrange(padj,-abs(NES))

    # the leadingEdge column is a list, collapse it to save the table
    df_tables_GSEA_all <- res %>%
      mutate(leadingEdge = map_chr(leadingEdge, ~paste0(.x,collapse = "|"))) %>%
      mutate(dataset = run, .before = 1)

    head(df_tables_GSEA_all,n=20)
    write_tsv(df_tables_GSEA_all,file = paste0("../../out/R45_pixi_renv/table/06_GSEA_",prefix,".tsv"))

    # COLLAPSE REDUNDANT ----------------------------------------------------
    collapsed <- collapsePathways(res, pathways, ranks)
    mainPathways <- res %>%
      filter(pathway %in% collapsed$mainPathways) %>%
      arrange(padj,-abs(NES)) %>%
      pull(pathway)

    df_tables_GSEA_all_non_redundant <- df_tables_GSEA_all %>%
      filter(pathway %in% mainPathways)

    write_tsv(df_tables_GSEA_all_non_redundant,file = paste0("../../out/R45_pixi_renv/table/06_GSEA_",prefix,"_non_redundant.tsv"))

    # plots ------------------------------------------------------------------
    plot_volcano <- function(df){
      df %>%
        # shorten the label of the pathway
        mutate(pathway2 = str_remove(pathway,pattern = paste0("^",coll,"_|^KEGG_")) %>%
                 str_sub(start = 1,end = 35)) %>%
        ggplot(aes(y = -log10(padj),x = NES,label = pathway2)) + geom_point(aes(size = size),alpha = 0.2) + facet_wrap(~dataset) + theme_bw() +
        geom_text_repel(size = 2,
                        point.padding = 0,
                        min.segment.length = 0,
                        max.time = 1, max.iter = 1e5,
                        box.padding = 0.8,
                        segment.alpha = 0.1,max.overlaps = 8)
    }

    ggsave(plot = plot_volcano(df_tables_GSEA_all_non_redundant),paste0("../../out/R45_pixi_renv/plot/06_GSEA_",prefix,"_non_redundant.pdf"),width = 5,height = 5)

    ggsave(plot = plot_volcano(df_tables_GSEA_all),paste0("../../out/R45_pixi_renv/plot/06_GSEA_",prefix,"_all.pdf"),width = 5,height = 5)

    # plot profile of the top non redundant pathways
    plot_pathway <- lapply(head(mainPathways,5),function(x){
      plotEnrichment(pathways[[x]], ranks) + labs(title = x)
    })
    if(length(plot_pathway) > 0){
      ggsave(plot = wrap_plots(plot_pathway),paste0("../../out/R45_pixi_renv/plot/06_GSEA_profile_",prefix,"_non_redundant.pdf"),width = 15,height = 10)
    }

    # plot profile of the top pathways
    plot_pathway <- lapply(head(res$pathway,9),function(x){
      plotEnrichment(pathways[[x]], ranks) + labs(title = x)
    })
    if(length(plot_pathway) > 0){
      ggsave(plot = wrap_plots(plot_pathway),paste0("../../out/R45_pixi_renv/plot/06_GSEA_profile_",prefix,"_all.pdf"),width = 15,height = 15)
    }
  })
})
