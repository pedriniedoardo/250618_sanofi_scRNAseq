# AIM ---------------------------------------------------------------------
# explore the output of the simulated KO of CD40 and CD40LG in the brain IMM dataset
# adapted from scr/test/03_run_scTenifoldKnk_testSmall_01_out.R
# run from the project root (analysis/R45_pixi_renv)

# libraries ---------------------------------------------------------------
library(tidyverse)
library(ggrepel)
library(ggridges)

# parameters --------------------------------------------------------------
GOI <- c("CD40","CD40LG")
SUBSETS <- c("CCA","ALL")
# one run per cell selection and KO gene, e.g. IMM_CCA_KO_CD40
df_runs <- expand_grid(subset_id = SUBSETS, gene = GOI) %>%
  mutate(run_id = paste0("IMM_",subset_id,"_KO_",gene))

RUN <- df_runs$run_id %>% set_names()

# read in the output objects ----------------------------------------------
list_out <- map(RUN, function(run){
  # check the progress
  print(run)
  
  file <- paste0("../../out/R45_pixi_renv/object/04_out_scTenifoldKnk_",run,".rds")
  if(!file.exists(file)){
    message("missing output for ",run,": ",file)
    return(NULL)
  }
  readRDS(file)
}) %>%
  compact()

# save the ranked tables, plot the volcano --------------------------------
# run <- "IMM_CCA_KO_CD40"
list_out2 <- map(names(list_out) %>% set_names(), function(run){
  # check the progress
  gene <- df_runs %>% filter(run_id == run) %>% pull(gene)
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
    ggplot(aes(x=distance)) + geom_histogram() + theme_bw() + ggtitle(run) +
    scale_x_continuous(trans = "sqrt")
  ggsave(paste0("../../out/R45_pixi_renv/plot/05_distance_scTenifoldKnk_",run,".pdf"),width = 5,height = 4)
  
  return(full_df)
})

# plot the whole set together ---------------------------------------------
df_all <- list_out2 %>%
  bind_rows(.id = "run_id")

# genes with zero distance (dropped by log scales)
df_all %>%
  filter(distance == 0) %>%
  count(run_id)

# KO gene of each run
df_ko <- df_all %>%
  left_join(df_runs %>% select(run_id, ko_gene = gene), by = "run_id") %>%
  filter(gene == ko_gene)

# smallest distance among the significant genes in each run (significance threshold)
df_thr <- df_all %>%
  filter(p.adj < 0.05) %>%
  group_by(run_id) %>%
  summarise(thr = min(distance))

# overlay the distance distributions of all the runs
lower <- min(df_all$distance[df_all$distance > 0])

breaks_log0 <- function(n = 5, base = 10, lower) {
  function(x) {
    hi <- max(x, na.rm = TRUE)
    if (!is.finite(hi) || hi <= 0) return(0)
    c(scales::breaks_log(n, base)(c(lower, hi)))
  }
}

# x scale shared by all the distance plots
# pseudo-log keeps the zero-distance gene; the breaks start at the smallest positive distance
scale_x_distance <- scale_x_continuous(
  trans  = scales::pseudo_log_trans(sigma = lower, base = 10),
  breaks = breaks_log0(lower = lower)
)

df_all %>%
  ggplot(aes(x = distance,
             y = run_id)) +
  geom_density_ridges() +
  scale_x_distance +
  theme_bw()
ggsave("../../out/R45_pixi_renv/plot/05_distance_density_scTenifoldKnk_all.pdf", width = 6, height = 4)

# one facet per run, with the KO gene (blue) and the significance threshold (red)
df_all %>%
  ggplot(aes(x = distance)) +
  geom_histogram(bins = 60) +
  geom_vline(data = df_thr, aes(xintercept = thr), col = "red", linetype = "dashed") +
  geom_vline(data = df_ko, aes(xintercept = distance), col = "blue") +
  facet_wrap(~run_id, ncol = 1, scales = "free_y") +
  scale_x_distance +
  theme_bw() +
  theme(strip.background = element_blank())
ggsave("../../out/R45_pixi_renv/plot/05_distance_hist_scTenifoldKnk_all.pdf", width = 6, height = 8)

# distance vs significance (-log10 p.adj), one facet per run
# the 5 genes with the largest distance in each run are labelled
df_top <- df_all %>%
  group_by(run_id) %>%
  slice_max(distance, n = 5, with_ties = FALSE) %>%
  ungroup()

df_all %>%
  mutate(col = factor(case_when(p.adj < 0.05 ~ 1, T ~ 0))) %>%
  ggplot(aes(x = distance, y = -log10(p.adj), col = col)) +
  geom_point(alpha = 0.5) +
  geom_text_repel(data = df_top, aes(label = gene), size = 2, col = "black",
                  box.padding = unit(0.35, "lines"), point.padding = unit(0.3, "lines")) +
  facet_wrap(~run_id, ncol = 1) +
  scale_x_distance +
  scale_color_manual(values = c("black","red")) +
  theme_bw() +
  theme(strip.background = element_blank(), legend.position = "none")
ggsave("../../out/R45_pixi_renv/plot/05_distance_vs_padj_scTenifoldKnk_all.pdf", width = 5, height = 8)
