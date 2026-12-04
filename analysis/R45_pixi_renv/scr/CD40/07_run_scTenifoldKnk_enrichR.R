# AIM ---------------------------------------------------------------------
# enrichR on the significant genes (p.adj < 0.05) from the simulated KO of CD40 and CD40LG in the brain IMM dataset
# adapted from scr/test/test_out_IMMUNE_enrichr_BTK.R
# needs internet access (queries the enrichR server): run it from a node with internet access
# run from the project root (analysis/R45_pixi_renv)

# libraries ---------------------------------------------------------------
library(tidyverse)
library(enrichR)
library(scales)

# parameters --------------------------------------------------------------
GOI <- c("CD40","CD40LG")
SUBSETS <- c("CCA","ALL")
# one run per cell selection and KO gene, e.g. IMM_CCA_KO_CD40
df_runs <- expand_grid(subset_id = SUBSETS, gene = GOI) %>%
  mutate(run = paste0("IMM_",subset_id,"_KO_",gene))
RUNS <- setNames(df_runs$gene, df_runs$run)

# DB selection ------------------------------------------------------------
dbs <- listEnrichrDbs()
# filter for the db of interest
dbs %>%
  filter(str_detect(libraryName,pattern = "Atlas|Azim"))

# full and short (KEGG + HALLMARK) selection
list_dbs <- list(
  full = c("KEGG_2021_Human","MSigDB_Hallmark_2020","Reactome_2016","Human_Gene_Atlas","Azimuth_Cell_Types_2021"),
  short = c("KEGG_2021_Human","MSigDB_Hallmark_2020")
)

# GENE SELECTION ----------------------------------------------------------
# list of significant genes for each KO
list_res_tot <- lapply(names(RUNS), function(run){
  file <- paste0("../../out/R45_pixi_renv/object/04_out_scTenifoldKnk_",run,".rds")
  if(!file.exists(file)){
    message("missing output for ",run,": ",file)
    return(NULL)
  }
  readRDS(file)$diffRegulation %>%
    filter(p.adj < 0.05) %>%
    pull(gene)
}) %>%
  setNames(names(RUNS)) %>%
  compact()

lapply(list_res_tot, length)

# query -------------------------------------------------------------------
for(run in names(list_res_tot)){
  genes <- list_res_tot[[run]]
  if(length(genes) == 0){
    message("no significant genes for ",run,", skipping enrichR")
    next
  }

  for(sel in names(list_dbs)){
    print(paste0("enrichR ",run," - ",sel))

    df_enrichr_annotation_enriched_tot <- enrichr(genes, list_dbs[[sel]]) %>%
      bind_rows(.id = "annotation")

    df_enrichr_annotation_enriched_tot %>%
      write_tsv(paste0("../../out/R45_pixi_renv/table/07_enrichR_",run,"_",sel,".tsv"))

    p <- df_enrichr_annotation_enriched_tot %>%
      group_by(annotation) %>%
      arrange(P.value) %>%
      dplyr::slice(1:20) %>%
      mutate(Term = str_sub(Term,start = 1,end = 30)) %>%
      mutate(Term = fct_reorder(Term, Combined.Score,.desc = F)) %>%
      ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() +
      facet_wrap(~annotation,ncol = 1,scales = "free")+theme_bw() +
      theme(strip.background = element_blank(),
            panel.border = element_rect(colour = "black", fill = NA)) +
      scale_color_gradientn(colors = c("red","blue"),
                            values = rescale(c(0,1)),
                            limits = c(0,0.2)) +
      scale_x_continuous(expand = expansion(mult = 0.1)) +
      scale_y_discrete(expand = expansion(mult = 0.1)) +
      ggtitle(run)

    ggsave(plot = p,paste0("../../out/R45_pixi_renv/plot/07_enrichR_",run,"_",sel,".pdf"),
           width = 7,height = ifelse(sel == "full",15,7))
  }
}
