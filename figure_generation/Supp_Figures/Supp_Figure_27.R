#==============================================#
# MAJIQTL repliaction #
# Supp-Figure-27#
#==============================================#
library(data.table)
library(ggplot2)
library(stringi)
library(stringr)
library(dplyr)
library(ggsci)
library(tidyverse)
library(ggpubr)
library(magrittr)
library(scales)
library(ggrastr)
library(ggupset)

setwd("/path/to/GTOP_code/supp/supp_fig27")

# Supp.Fig.27a: sGene overlapping --------------------------------------------------------
df <- fread("./input/Supp_Fig27a.txt")
df$category <- factor(
  df$category,
  levels = c( "Tensor-QTL Unique", "majiQTL Unique","Overlap")
)
df$gtype <- factor(
  df$gtype, 
  levels = c("SNP", "TR", "SV")
)

ggplot(df, aes(x = tissue, y = proportion, fill = category)) +
    geom_bar(stat = "identity", width = 0.75) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    scale_y_continuous(labels = function(x) abs(x),name = "Proportion (%)") +
    scale_fill_manual(
      values = c("Overlap" = "#C48A6B","Tensor-QTL Unique" = "#7A8B8B","majiQTL Unique" = "#8B9A6E")) +
    facet_wrap(.~ gtype, ncol = 1, labeller = as_labeller(c(
    "SNP" = "Small variant",
    "TR"  = "TR",
    "SV"  = "SV"
  )))+
    labs(x = "Tissue",fill = "Category") +
    theme_pubr() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, size = 14)
    )


# Supp.Fig.27b: lead sQTL overlapping --------------------------------------------------------
df <- fread("./input/Supp_Fig27b.txt")
unique(df$category)
df$category <- factor(
  df$category,
  levels = c( "TensorQTL Unique", "MAJIQTL Unique","Overlap")
)
ggplot(df, aes(x = tissue, y = direction*proportion, fill = category)) +
    geom_bar(stat = "identity", width = 0.75) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    scale_y_continuous(labels = function(x) abs(x),name = "Proportion (%)") +
    scale_fill_manual(
      values = c("Overlap" = "#C48A6B","TensorQTL Unique" = "#7A8B8B","MAJIQTL Unique" = "#8B9A6E")) +
    facet_wrap(.~ genotype, ncol = 1, labeller = as_labeller(c(
    "SNP" = "Small variant",
    "TR"  = "TR",
    "SV"  = "SV"
  )))+
    labs(x = "Tissue",fill = "Category") +
    theme_pubr() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, size = 14)
    )

