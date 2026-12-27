#====================================#
# join finemapping res of sQTL #
# # Supp-Figure-37 # #
#===================================#

library(data.table)
library(dplyr)
library(magrittr)
library(ggplot2)
library(ggpubr)

setwd("/path/to/GTOP_code/supp/supp_fig37")

# high-effect juQTL join-fine mapping ---------------------------------------
plot_dat <- fread("./input/high-effect.juQTL.number_of_CS.txt")
tissue_order <- c(
  "Pancreas_Tail", "Adrenal_Gland","Pancreas_Head",  "Liver", "Pancreas_Body", 
 "Gallbladder", "Adipose", "Whole_Blood", "Spleen", "Skin", "Muscle")
p1 <- plot_dat %>%
  mutate(Tissue = factor(Tissue, levels = tissue_order),class = factor(class)) %>%
  ggplot(aes(x = Tissue, y = n, fill = class)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = rep("#8090B4", 3), guide = "none") +
  theme_pubr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(x = "Tissues", y = "# of credible sets")

df_prop <- plot_dat %>%group_by(Tissue) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>% mutate(type = case_when(
    class == 0 ~ "PC_snv",
    class == 1 ~ "PC_sv_tr",
    class == 2 ~ "PC_sv_trLead")) %>%
  dplyr::select(Tissue, type, prop)

p2 <- df_prop %>%
  mutate(Tissue = factor(Tissue, levels = tissue_order)) %>%
  ggplot(aes(x = Tissue, y = prop, fill = type)) +
  geom_col(position = "stack") +
  scale_fill_manual(breaks = c("PC_snv", "PC_sv_tr", "PC_sv_trLead"),
                    values = c("#bdbdbd", "#fc9272", "#de2d26")) +
  theme_pubr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(x = "Tissues", y = "Proportion of credible sets")

cowplot::plot_grid(p1,p2,ncol = 2)

# high-effect tuQTL join-fine mapping ---------------------------------------
plot_dat <- fread("./input/high-effect.tuQTL.number_of_CS.txt")
tissue_order <- c(
  "Adrenal_Gland", "Adipose","Liver","Pancreas_Tail",  "Pancreas_Head","Pancreas_Body",
  "Gallbladder","Whole_Blood","Spleen", "Skin","Muscle" )
p1 <- plot_dat %>%
  mutate(Tissue = factor(Tissue, levels = tissue_order),class = factor(class)) %>%
  ggplot(aes(x = Tissue, y = n, fill = class)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = rep("#8090B4", 3), guide = "none") +
  theme_pubr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(x = "Tissues", y = "# of credible sets")

df_prop <- plot_dat %>%group_by(Tissue) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>% mutate(type = case_when(
    class == 0 ~ "PC_snv",
    class == 1 ~ "PC_sv_tr",
    class == 2 ~ "PC_sv_trLead")) %>%
  dplyr::select(Tissue, type, prop)

p2 <- df_prop %>%
  mutate(Tissue = factor(Tissue, levels = tissue_order)) %>%
  ggplot(aes(x = Tissue, y = prop, fill = type)) +
  geom_col(position = "stack") +
  scale_fill_manual(breaks = c("PC_snv", "PC_sv_tr", "PC_sv_trLead"),
                    values = c("#bdbdbd", "#fc9272", "#de2d26")) +
  theme_pubr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(x = "Tissues", y = "Proportion of credible sets")

cowplot::plot_grid(p1,p2,ncol = 2)
