# AIM ---------------------------------------------------------------------
# explore the output of the simulated KO of CD40 and CD40LG in the brain IMM dataset
# adapted from scr/test/03_run_scTenifoldKnk_testSmall_01_out.R
# run from the project root (analysis/R45_pixi_renv)

# libraries ---------------------------------------------------------------
library(tidyverse)
library(ggrepel)

# parameters --------------------------------------------------------------
GOI <- c("CD40","CD40LG")
SUBSETS <- c("CCA","ALL")
# one run per cell selection and KO gene, e.g. IMM_CCA_KO_CD40
df_runs <- expand_grid(subset_id = SUBSETS, gene = GOI) %>%
  mutate(run = paste0("IMM_",subset_id,"_KO_",gene))
RUNS <- setNames(df_runs$gene, df_runs$run)

# read in the output objects ----------------------------------------------
list_out <- lapply(names(RUNS), function(run){
  gene <- RUNS[[run]]
  file <- paste0("../../out/R45_pixi_renv/object/04_out_scTenifoldKnk_",run,".rds")
  if(!file.exists(file)){
    message("missing output for ",run,": ",file)
    return(NULL)
  }
  readRDS(file)
}) %>%
  setNames(names(RUNS)) %>%
  compact()

# save the ranked tables, plot the volcano --------------------------------
lapply(names(list_out), function(run){
  gene <- RUNS[[run]]
  full_df <- list_out[[run]]$diffRegulation %>%
    mutate(dataset = run) %>%
    mutate(log2FC = log2(FC))

  # number of significant genes
  print(paste0(run," significant genes: ",sum(full_df$p.adj < 0.05)))

  # where is the KO gene
  full_df %>%
    arrange(desc(distance)) %>%
    mutate(row = row_number()) %>%
    filter(gene == !!gene) %>%
    print()

  # save the tables
  full_df %>%
    write_tsv(paste0("../../out/R45_pixi_renv/table/05_scTenifoldKnk_",run,"_all.tsv"))

  full_df %>%
    filter(p.adj < 0.05) %>%
    write_tsv(paste0("../../out/R45_pixi_renv/table/05_scTenifoldKnk_",run,"_significant.tsv"))

  # volcano plot
  test_plot <- full_df %>%
    mutate(col = case_when(p.adj<0.05 ~1,
                           T~0)) %>%
    mutate(col = factor(col))

  test_plot %>%
    ggplot(aes(x=log2FC,y=-log(p.adj))) +
    geom_point(data = test_plot[test_plot$col==0,],aes(x=log2FC,y=-log(p.adj),col=col),alpha=0.05)+
    geom_point(data = test_plot[test_plot$col==1,],aes(x=log2FC,y=-log(p.adj),col=col),alpha=0.8)+
    scale_color_manual(values = c("black","red"))+
    geom_text_repel(
      data = test_plot[test_plot$col==1,],
      aes(label = gene),
      size = 2,
      box.padding = unit(0.35, "lines"),
      point.padding = unit(0.3, "lines")) +
    theme_bw()+
    theme(legend.position = "none")+
    ggtitle(run)
  ggsave(paste0("../../out/R45_pixi_renv/plot/05_volcano_scTenifoldKnk_",run,".pdf"),width = 5,height = 4)

  # plot the distance
  full_df %>%
    ggplot(aes(x=distance)) + geom_histogram() + theme_bw() + ggtitle(run)
  ggsave(paste0("../../out/R45_pixi_renv/plot/05_distance_scTenifoldKnk_",run,".pdf"),width = 5,height = 4)
})
