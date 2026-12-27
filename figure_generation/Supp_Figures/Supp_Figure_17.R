#===============================================#
#  short-read sequencing-depth downsampling #
# Supp-Figure-17                         #
#===============================================#
setwd("/path/to/GTOP_code/supp/supp_fig17.downsample")
# Supp.Fig.17a ----------------------------------------------------------

library(ggplot2)
library(dplyr)
library(broom)
load("./input/result.RData")

my_colors <- c(
  "lncRNA"         = "#913627",
  "Pseudogene"     = "#a07db7",
  "protein_coding" = "#8a9cc4",
  "Other"          = "#7aa82c"
  
)

lm_stats <- result %>%
  group_by(gene_type) %>%
  summarise(
    lm_res = list(tidy(lm(n_genes ~ as.numeric(type)))),
    .groups = "drop"
  ) %>%
  tidyr::unnest(lm_res) %>%
  filter(term == "as.numeric(type)") %>%
  mutate(
    label = sprintf("slope = %.1f\np = %.2e", estimate, p.value)
  )
lm_stats <- lm_stats %>%
  mutate(
    p_label = ifelse(
      p.value < 2.2e-16,
      "p < 2.2e-16",
      sprintf("p = %.2e", p.value)
    ),
    label = sprintf("slope = %.1f\n%s", estimate, p_label)
  )
p1 <- ggplot(result, aes(x = type, y = n_genes, fill = gene_type, color = gene_type)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.6) +
  stat_smooth(
    aes(x = as.numeric(type), y = n_genes, color = gene_type),
    method = "loess",
    se = TRUE,
    linewidth = 1
  ) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  geom_text(
    data = lm_stats,
    aes(label = label),
    x = Inf, y = Inf,
    hjust = 1.1, vjust = 1.3,
    inherit.aes = FALSE,
    size = 3.5
  ) +
  labs(
    x = "Sequencing depth (Million reads)",
    y = "Number of expressed genes",
    fill = "Gene type",
    color = "Gene type"
  ) +
  theme_classic(base_size = 14) +
  theme(panel.grid.major.x = element_blank()) +
  facet_wrap(~ gene_type, scales = "free_y")

p1


# Supp.Fig.17b --------------------------------------------------------------
load("./input/data_b.RData")

p2 <- ggplot(data_b,
             aes(x = Tissue,
                 y = total_new_gs/1000,
                 fill = g_type)) +
  
  geom_col(
    position = "stack",
    width = 0.75,
    alpha = 0.75
  ) +
  
  scale_fill_manual(
    values = c(
      "lncRNA"         = "#913627",
      "Pseudogene"     = "#a07db7",
      "protein_coding" = "#8a9cc4",
      "Other"          = "#7aa82c"
    )
  ) +
  
  guides(
    fill = guide_legend(reverse = TRUE)
  ) +
  
  labs(
    x    = NULL,
    y    = "Number of expressed genes(10^3)\n(190M vs 80M)",
    fill = "Gene type"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(
      angle = 45, hjust = 1, size = 9),
    panel.grid.major.x = element_blank(),
    legend.position = "top"
  )

p2

# Supp.Fig.17c -----------------------------------------------------------------

load("./input/data_c.RData")

p <- ggplot(df_long, aes(x = Tissue, y = count/10000, fill = type)) +
  geom_col(position = position_stack(reverse = TRUE)) +   
  labs(
    x = "Tissue",
    y = "Number of Expressed transcript (10^4)",
    fill = "Gene category"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
  ) +
  scale_fill_manual(
    values = c(
      "novel" = "#929caf",
      "know"   = "#C9CACB"
    )
  )
print(p)

# Supp.Fig.17d -----------------------------------------------------------------

load("input/plot_e.RData")
load("input/plot_s.RData")

df <- plot_e %>% 
  group_by(Var1) %>%
  mutate(total = sum(Freq)) %>%
  ungroup() %>%
  arrange(desc(total)) %>%
  mutate(Var1 = factor(Var1, levels = unique(Var1)))

p <- ggplot(df, aes(x = Var1, y = Freq, fill = Var2)) +
  geom_col() +
  labs(
    x = "Tissue",
    y = "number of eQTLs",
    fill = "Variant type"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
  )+
  scale_fill_manual(
    values = c("SNV" = "#B3BCD2", "SV" = "#4E989D","TR" = "#AB5E53")   # 根据实际情况修改
  )
p
df <- plot_s %>% 
  group_by(Var1) %>%
  mutate(total = sum(Freq)) %>%
  ungroup() %>%
  arrange(desc(total)) %>%
  mutate(Var1 = factor(Var1, levels = unique(Var1)))

p <- ggplot(df, aes(x = Var1, y = Freq, fill = Var2)) +
  geom_col() +
  labs(
    x = "Tissue",
    y = "number of sQTLs",
    fill = "Variant type"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
  )+
  scale_fill_manual(
    values = c("SNV" = "#B3BCD2", "SV" = "#4E989D","TR" = "#AB5E53")   # 根据实际情况修改
  )
p
