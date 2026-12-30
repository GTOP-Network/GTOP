#==============================================#
# Coloc_information #
# Supp-Figure-44#
#==============================================#
library(data.table)
library(ggplot2)
library(ggrastr)
library(ggpubr)
setwd(
    "/path/to/GTOP_code/supp/supp_fig44.Coloc_information/input"
)

# Supp.Fig.44a:  ---------------------------------------------------
gwas_loci_list <- readRDS("supp_fig44a_data.rds")

UpSetR::upset(
    UpSetR::fromList(gwas_loci_list),
    sets = names(gwas_loci_list)[4:1],
    keep.order = T,
    nsets = length(gwas_loci_list),
    nintersects = NA,
    order.by = "freq",
    show.numbers = "yes",
    mainbar.y.label = "Intersection size",
    sets.x.label = "Set size"
)


# Supp.Fig.44b:  ---------------------------------------------------
plot_data <- fread("supp_fig44b_data.txt")

ggplot(
    plot_data,
    aes(x = pp4_1, y = pp4_2)
) +
    rasterise(
        geom_point(
            # aes(shape = high_pip),
            size = 1.5,
            fill = "#bfbebe",
            color = "black",
            shape = 21
        ),
        dpi = 600
    ) +
    labs(
        title = "Correlation between naive coloc and susie coloc",
        x = "PP4 from naive coloc",
        y = "PP4 from susie coloc",
    ) +
    theme_pubr() +
    coord_equal() +
    geom_smooth(
        method = "lm",
        se = TRUE,
        color = "#d56e3d",
        fill = "#cbc9e2"
    ) +
    scale_x_continuous(limits = c(0.8, 1)) +
    scale_y_continuous(limits = c(0.8, 1)) +
    ggpubr::stat_cor()

# Supp.Fig.44c:  ---------------------------------------------------
df_plot <- fread("supp_fig44c_data.txt")
df_plot$threshold1 <- as.character(df_plot$threshold1)
df_plot$threshold2 <- as.character(df_plot$threshold2)
df_plot$threshold3 <- factor(
    as.character(df_plot$threshold3),
    levels = as.character(unique(sort(df_plot$threshold3, decreasing = T)))
)

ggplot(
    df_plot,
    aes(
        x = threshold3,
        y = count
    )
) +
    geom_col(width = 0.65) +
    geom_text(
        aes(label = count),
        vjust = -0.3,
        size = 3.2
    ) +
    facet_grid(threshold1 ~ threshold2, scales = "free_x") +
    labs(
        x = "p12",
        y = "Count",
        title = "Effect of threshold combinations on count"
    ) +
    theme_pubr() +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        )
    ) +
    expand_limits(y = max(df_plot$count) * 1.08)


# Supp.Fig.44d:  ---------------------------------------------------
locus_lvl <- readRDS("supp_fig44d_data.rds")
locus_lvl <- readRDS("supp_fig44d_data.rds")

tmp_plot_df <- locus_lvl[
  , .N, by = .(phecode_abbr, best_status)
]

order_df <- dcast(
  tmp_plot_df,
  phecode_abbr ~ best_status,
  value.var = "N",
  fill = 0
)
order_df <- order_df |>
  mutate(
    total = coloc + eQTL_no_coloc + no_eQTL
  ) |>
  arrange(
    desc(coloc),
    desc(total)
  )
tmp_plot_df$phecode_abbr <- factor(
  tmp_plot_df$phecode_abbr,
  levels = order_df$phecode_abbr
)

tmp_plot_df$best_status <- factor(
  tmp_plot_df$best_status,
  levels = c("no_eQTL", "eQTL_no_coloc", "coloc")
)

ggplot(tmp_plot_df, aes(phecode_abbr, N, fill = best_status)) +
  geom_col(width = 1) +
  scale_fill_manual(
    values = c(
      "no_eQTL"       = "#440154",
      "eQTL_no_coloc" = "#21918C",
      "coloc"         = "#FDE725"
    ),
    breaks = c("coloc", "eQTL_no_coloc", "no_eQTL"),
    labels = c(
      "Colocalized loci",
      "Non-coloc with eGene in locus",
      "Without eGene in locus"
    )
  ) +
  labs(
    y = "Number of GWAS loci",
    x = "GWAS traits or diseases",
    fill = NULL
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_line(linewidth = 0.2),
    axis.ticks.length.x = grid::unit(1, "pt"),
    legend.position = "inside",
    legend.position.inside = c(0.78, 0.80),
    legend.background = element_blank()
  )
# Supp.Fig.44e:  ---------------------------------------------------
or_results <- readRDS("supp_fig44e_data.rds")

ggplot(or_results, aes(x = OR, y = feature)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.7) +
    geom_errorbarh(
        aes(xmin = lower, xmax = upper),
        height = 0.16,
        linewidth = 0.8
    ) +
    geom_point(size = 3.4) +
    scale_x_log10(
      breaks = c(0.75, 1.00, 1.25, 1.50),
      labels = c("0.75", "1.00", "1.25", "1.50")
    ) +
    labs(
        title = "Locus features associated with colocalization",
        # subtitle = "Odds ratio for colocalization per 1-SD increase in each feature",
        x = "Odds ratio (95% CI; log scale)",
        y = NULL
    ) +
    theme_classic(base_size = 14) +
    theme(
        plot.title = element_text(face = "bold"),
        axis.line.y = element_blank()
    )


# Supp.Fig.44f:  ---------------------------------------------------
gene_assignment_df <- fread("supp_fig44f_data.txt")

ggplot(gene_assignment_df, aes(value, type, fill = type2)) +
    geom_col(position = "fill") +
    labs(y = "", x = "Gene assianment", fill = "Locus class") +
    scale_fill_manual(values = c("#e38785", "#95bce4")) +
    theme_classic()
