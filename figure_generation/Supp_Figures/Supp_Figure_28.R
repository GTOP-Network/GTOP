#==============================================#
# LRS specific QTL tagged by nearby samll variant #
# Supp-Figure-28#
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

setwd("/path/to/GTOP_code/supp/supp_fig28. R1.7-LRS-specific.QTL/input/")

# Supp.Fig.28a: SV eQTL --------------------------------------------------------

dat <- fread("Supp_Fig28a.sv_eqtl.txt") 
ggplot(dat %>% mutate(tissue = factor(tissue, levels = dat %>%
                                                  group_by(tissue) %>%
                                                  summarise(total_variants = sum(n_pairs), .groups = "drop") %>%
                                                  arrange(desc(total_variants)) %>%
                                                  pull(tissue)),
                                combo_group  = factor(combo_group, levels = c( "Specific_LowLD","Specific_HighLD","Overlap (all)"))), 
       aes(x = tissue, y = n_pairs, fill = combo_group)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "",y = "Number of SV-eQTLs",fill = "Class" ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),legend.position = "right")+
  scale_fill_manual(values = c("Specific_HighLD"="#cf928f","Specific_LowLD"="#933628","Overlap (all)"= "#8b9dc5"))

# Supp.Fig.28b: TR eQTL --------------------------------------------------------

dat <- fread("Supp_Fig28b.tr_eqtl.txt") 
ggplot(dat %>% mutate(tissue = factor(tissue, levels = dat %>%
                                                             group_by(tissue) %>%
                                                             summarise(total_variants = sum(n_pairs), .groups = "drop") %>%
                                                             arrange(desc(total_variants)) %>%
                                                             pull(tissue)),
                                           combo_group  = factor(combo_group, levels = c( "Specific_LowLD","Specific_HighLD","Overlap (all)"))), 
                  aes(x = tissue, y = n_pairs, fill = combo_group)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "",y = "Number of TR-eQTLs",fill = "Class" ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),legend.position = "right")+
  scale_fill_manual(values = c("Specific_HighLD"="#cf928f","Specific_LowLD"="#933628","Overlap (all)"= "#8b9dc5"))


