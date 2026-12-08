RNA-seq Meta-analysis Pipeline (1. Metafor_Random_Effects-Meta-analysis)

This repository provides R script for performing a random-effects meta-analysis of differential gene expression across multiple RNA-seq studies.

Starting from DESeq2 output tables, the pipeline:

1. Imports differential expression results from individual studies.
2. Filters genes present in at least two of three datasets.
3. Combines study-specific log2 fold changes using random-effects meta-analysis.
4. Estimates pooled log2 fold changes (pLog2FC) and 95% confidence intervals using REML.
5. Adjusts significance values using the Benjamini-Hochberg false discovery rate (FDR) procedure.
6. Calculates gsea ranking using Z-score for downstream analysis

Included datasets used in code: Use Ctrl + F to highlight and replace data sets with your data sets

1. GSE306603
2. GSE240304
3. GSE313125
