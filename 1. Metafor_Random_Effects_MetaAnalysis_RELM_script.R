###############################################################
## Random-effects REML meta-analysis pipeline for RNAseq
## All genes common to 2/3 RNA-seq data sets
## Jordan Swiderski
## Last updated: 22-10-2026
###############################################################

## Steps:
# Load in packages 
# Load in data (DESeq2 results as .csv file)
# Clean each dataset and rename columns for rquired information
# Filters genes present in at least two of three data sets
# Create combined DESeq2 results table 
# Perform Random-effects REML meta-analysis with multiple-test correction
# Combine meta-analysis results into one table 
# Save completed meta-analysis 
# Save GSEA ranking using (Wald statistic or Z-score: pooledLog2FC/SE)

rm(list = ls())
gc()

library(tidyverse)

if (!requireNamespace("metafor", quietly = TRUE))
  install.packages("metafor")

library(metafor)

###############################################################
## Load DESeq2 results from .csv
###############################################################

gse240304 <- read.csv( #Add dataset 1
  "GSE240304_DESeq2.csv",
  stringsAsFactors = FALSE
)

gse306603 <- read.csv( #Add dataset 2
  "GSE306603_DESeq2.csv",
  stringsAsFactors = FALSE
)

gse313125 <- read.csv( #Add dataset 3
  "GSE313125_DESeq2.csv",
  stringsAsFactors = FALSE
)

###############################################################
## Clean each data set for ("Gene", "log2FoldChange", "lfcSE","pvalue","padj") required columns
###############################################################

gse240304_clean <- gse240304[
  !is.na(gse240304$Gene) &
    !is.na(gse240304$log2FoldChange) &
    !is.na(gse240304$lfcSE) &
    !is.na(gse240304$pvalue) &
    gse240304$pvalue > 0 &
    gse240304$pvalue <= 1,
  c(
    "Gene",
    "log2FoldChange",
    "lfcSE",
    "pvalue",
    "padj"
  )
]

gse306603_clean <- gse306603[
  !is.na(gse306603$Gene) &
    !is.na(gse306603$log2FoldChange) &
    !is.na(gse306603$lfcSE) &
    !is.na(gse306603$pvalue) &
    gse306603$pvalue > 0 &
    gse306603$pvalue <= 1,
  c(
    "Gene",
    "log2FoldChange",
    "lfcSE",
    "pvalue",
    "padj"
  )
]

gse313125_clean <- gse313125[
  !is.na(gse313125$Gene) &
    !is.na(gse313125$log2FoldChange) &
    !is.na(gse313125$lfcSE) &
    !is.na(gse313125$pvalue) &
    gse313125$pvalue > 0 &
    gse313125$pvalue <= 1,
  c(
    "Gene",
    "log2FoldChange",
    "lfcSE",
    "pvalue",
    "padj"
  )
]


###############################################################
## Remove duplicate genes in each data set if present
###############################################################

gse240304_clean <- gse240304_clean[
  !duplicated(gse240304_clean$Gene),
]

gse306603_clean <- gse306603_clean[
  !duplicated(gse306603_clean$Gene),
]

gse313125_clean <- gse313125_clean[
  !duplicated(gse313125_clean$Gene),
]


###############################################################
## Rename columns in each data set
###############################################################

names(gse240304_clean)[
  names(gse240304_clean) == "log2FoldChange"
] <- "log2FC_240304"

names(gse240304_clean)[
  names(gse240304_clean) == "lfcSE"
] <- "lfcSE_240304"

names(gse240304_clean)[
  names(gse240304_clean) == "pvalue"
] <- "p_240304"

names(gse240304_clean)[
  names(gse240304_clean) == "padj"
] <- "padj_240304"


names(gse306603_clean)[
  names(gse306603_clean) == "log2FoldChange"
] <- "log2FC_306603"

names(gse306603_clean)[
  names(gse306603_clean) == "lfcSE"
] <- "lfcSE_306603"

names(gse306603_clean)[
  names(gse306603_clean) == "pvalue"
] <- "p_306603"

names(gse306603_clean)[
  names(gse306603_clean) == "padj"
] <- "padj_306603"


names(gse313125_clean)[
  names(gse313125_clean) == "log2FoldChange"
] <- "log2FC_313125"

names(gse313125_clean)[
  names(gse313125_clean) == "lfcSE"
] <- "lfcSE_313125"

names(gse313125_clean)[
  names(gse313125_clean) == "pvalue"
] <- "p_313125"

names(gse313125_clean)[
  names(gse313125_clean) == "padj"
] <- "padj_313125"


###############################################################
## Identify genes present in two/three datasets
###############################################################

# Create list of gene vectors
gene_lists <- list(
    gse240304_clean$Gene,
    gse306603_clean$Gene,
    gse313125_clean$Gene
  )

# Count occurrences acorss datasets
gene_counts <- table(unlist(lapply(gene_lists, unique)))

# Keep genes present in >= 2 studies
common_genes <- names(gene_counts[gene_counts >= 2])

cat(
  "Genes present in at least 2 of 3 datasets:",
  length(common_genes),
  "\n"
)

###############################################################
## Create combined meta-analysis table
###############################################################

meta_data <- gse240304_clean[
  gse240304_clean$Gene %in% common_genes,
  c(
    "Gene",
    "log2FC_240304",
    "lfcSE_240304",
    "p_240304",
    "padj_240304"
  )
]

meta_data <- merge(
  meta_data,
  gse306603_clean[
    gse306603_clean$Gene %in% common_genes,
    c(
      "Gene",
      "log2FC_306603",
      "lfcSE_306603",
      "p_306603",
      "padj_306603"
    )
  ],
  by = "Gene"
)

meta_data <- merge(
  meta_data,
  gse313125_clean[
    gse313125_clean$Gene %in% common_genes,
    c(
      "Gene",
      "log2FC_313125",
      "lfcSE_313125",
      "p_313125",
      "padj_313125"
    )
  ],
  by = "Gene"
)

###############################################################
## Random-effects REML meta-analysis
###############################################################

meta_results <- list()
meta_models <- list()

genes <- meta_data$Gene

for (g in genes) {
  
  dat <- data.frame(
    Gene = g,
    
    log2FoldChange = c(
      meta_data$log2FC_240304[meta_data$Gene == g],
      meta_data$log2FC_306603[meta_data$Gene == g],
      meta_data$log2FC_313125[meta_data$Gene == g]
    ),
    
    lfcSE = c(
      meta_data$lfcSE_240304[meta_data$Gene == g],
      meta_data$lfcSE_306603[meta_data$Gene == g],
      meta_data$lfcSE_313125[meta_data$Gene == g]
    )
  )
# Run the meta-analysis Model
  model <- rma(
    yi = log2FoldChange, #Log2FC change from DESeq2
    sei = lfcSE, #Standard errors from DESeq2 (unshrunk!)
    method = "REML", #Random effects maximum likelihood 
    data = dat
  )
  
  meta_models[[g]] <- model
  
  meta_results[[g]] <- data.frame(
    
    Gene = g,
    
    Studies = nrow(dat),
    
    Pooled_log2FC = as.numeric(model$b),
    
    SE = model$se,
    
    CI_lower = model$ci.lb,
    
    CI_upper = model$ci.ub,
    
    z = model$zval,
    
    pvalue = model$pval,
    
    Tau2 = model$tau2,
    
    I2 = model$I2,
    
    Q = model$QE,
    
    Q_pvalue = model$QEp,
    
    Direction =
      ifelse(
        as.numeric(model$b) > 0,
        "Up",
        ifelse(
          as.numeric(model$b) < 0,
          "Down",
          "No direction"
        )
      )
  )
}

###############################################################
## Combine meta-analysis results
###############################################################

meta_summary <- bind_rows(meta_results)

###############################################################
## Multiple-testing correction
###############################################################

meta_summary <- meta_summary %>%
  mutate(
    padj = p.adjust(
      pvalue,
      method = "BH"
    ),
    
    Significant = padj < 0.05
  )

###############################################################
## Add signed REML Z statistic
###############################################################

meta_summary <- meta_summary %>%
  mutate(
    REML_Z = Pooled_log2FC / SE
  )

###############################################################
## Order by adjusted P value
###############################################################

meta_summary <- meta_summary %>%
  arrange(padj)

###############################################################
## Save complete meta-analysis results
###############################################################

write.csv(
  meta_summary,
  "meta-analysis_all_genes_REML.csv",
  row.names = FALSE
)

saveRDS(
  meta_summary,
  "meta-analysis_all_genes_REML.rds"
)

saveRDS(
  meta_models,
  "meta_models_all_genes_REML.rds"
)

###############################################################
## Save GSEA ranking
###############################################################

gsea_rank <- meta_summary$REML_Z

names(gsea_rank) <- meta_summary$Gene

gsea_rank <- sort(
  gsea_rank,
  decreasing = TRUE
)

saveRDS(
  gsea_rank,
  "REML_GSEA_rank.rds"
)


###############################################################
## Summary
###############################################################

cat(
  "\nMeta-analysis complete.\n"
)

cat(
  "Genes analysed:",
  nrow(meta_summary),
  "\n"
)

cat(
  "Significant genes (BH < 0.05):",
  sum(meta_summary$Significant),
  "\n"
)

cat(
  "Upregulated:",
  sum(
    meta_summary$Significant &
      meta_summary$Direction == "Up"
  ),
  "\n"
)

cat(
  "Downregulated:",
  sum(
    meta_summary$Significant &
      meta_summary$Direction == "Down"
  ),
  "\n"
)