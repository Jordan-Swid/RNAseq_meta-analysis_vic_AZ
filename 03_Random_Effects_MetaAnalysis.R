###############################################################
## Random-effects meta-analysis
###############################################################

rm(list = ls())
gc()

library(tidyverse)
if (!requireNamespace("metafor", quietly = TRUE))
  install.packages("metafor")
library(metafor)

source("config.R")
source("gene_categories.R")

##Load table
master_RAS <-
  read.csv(
    "results/tables/Master_RAS_Table.csv",
    stringsAsFactors = FALSE)

agreement_summary <-
  read.csv(
    "results/tables/Agreement_Summary.csv",
    stringsAsFactors = FALSE)

##Keep only genes expressed in >2 studies
gene_counts <-
  master_RAS %>%
  group_by(Gene) %>%
  summarise(
    Studies = n(),
    .groups = "drop"
  )

master_meta <-
  master_RAS %>%
  inner_join(
    gene_counts,
    by = "Gene"
  ) %>%
  filter(
    Studies >= 2
  )

##Perform meta-analysis for every gene 
meta_results <- list()
meta_models <- list()
genes <- unique(master_meta$Gene)
for(g in genes){
  dat <-
    master_meta %>%
    filter(
      Gene == g
    )
  
  model <-
    rma(
      yi = log2FoldChange,
      sei = lfcSE,
      method = "REML",
      data = dat
    )
  
  meta_models[[g]] <- model
  
  meta_results[[g]] <-
    data.frame(
      
      Gene = g,
      
      Category = unique(dat$Category),
      
      Studies = nrow(dat),
      
      Pooled_log2FC = as.numeric(model$b),
      
      SE = model$se,
      
      CI_lower = model$ci.lb,
      
      CI_upper = model$ci.ub,
      
      z = model$zval,
      
      pvalue = model$pval,
      
      Tau2 = round(model$tau2, 3),
      
      I2 = round(model$I2, 1),
      
      Q = model$QE,
      
      Q_pvalue = model$QEp,
      
      Direction =
        ifelse(
          as.numeric(model$b) > 0,
          "Up",
          "Down"
        ),
      
      significant =
        model$pval < 0.05
    )
}

##Combine results 
meta_summary <- bind_rows(meta_results)
saveRDS(meta_summary,"results/RDS/meta_summary.rds")

##Adjust for mutiple testing 
meta_summary <-
  meta_summary %>%
  mutate(
    
    padj =
      p.adjust(
        pvalue,
        method = "BH"
      ),
    
    Significant =
      padj < 0.05
  ) %>%
  arrange(padj)

##Order results 
meta_summary <-
  meta_summary %>%
  arrange(padj)
###############################################################
## Add agreement scores
###############################################################

meta_summary <-
  meta_summary %>%
  left_join(
    
    agreement_summary %>%
      select(
        Gene,
        Agreement
      ),
    by = "Gene"
  )

###############################################################
## Biological category summary
###############################################################

category_summary <-
  meta_summary %>%
  group_by(Category) %>%
  summarise(
    
    Genes =
      n(),
    
    Significant =
      sum(Significant),
    
    Upregulated =
      sum(Direction == "Up"),
    
    Downregulated =
      sum(Direction == "Down"),
    
    Mean_log2FC =
      mean(
        Pooled_log2FC,
        na.rm = TRUE
      ),
    
    Median_log2FC =
      median(
        Pooled_log2FC,
        na.rm = TRUE
      ),
    
    Mean_I2 =
      mean(
        I2,
        na.rm = TRUE
      ),
    
    Mean_Agreement =
      mean(
        Agreement,
        na.rm = TRUE
      ),
    
    .groups = "drop"
    
  ) %>%
  arrange(
    desc(Significant),
    desc(abs(Mean_log2FC))
  )

##Export
write.csv(meta_summary, "results/tables/MetaAnalysis_GeneResults.csv",
  row.names = FALSE)

##Save models 
saveRDS(meta_models, "results/RDS/meta_models.rds")

write.csv(category_summary, "results/tables/MetaAnalysis_CategorySummary.csv",
  row.names = FALSE)


##source("03_Random_Effects_MetaAnalysis.R")