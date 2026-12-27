#===============================================#
# Assessment of eQTL sharing between GTOP and GTEx #
# Supp-Figure-35#
#===============================================#

library(tidyverse)
library(data.table)
library(patchwork)

setwd(
    "/path/to/GTOP_code/supp/supp_fig35.Portability_three_metrics/"
)

# ------------ function
theme_pub <- function(base_size = 12) {
    theme_classic(base_size = base_size) +
        theme(
            axis.text = element_text(color = "black", size = base_size),
            axis.title = element_text(color = "black", size = base_size),
            axis.line = element_line(
                colour = "black",
                linewidth = 0.5,
                lineend = "round"
            ),
            axis.ticks = element_line(color = "black", linewidth = 0.5),
            axis.ticks.length = unit(0.15, "cm"),
            plot.title = element_text(face = "bold", hjust = 0),
            plot.subtitle = element_text(hjust = 0),
            legend.text = element_text(color = "black", size = base_size)
        )
}

summary_df1 <- readRDS("input/Fig35_data.rds")

summary_df1$type2 <- factor(
    summary_df1$type2,
    levels = c(
        "FDR",
        "ratio_wc",
        "ratio_mash",
        "ratio_uncertainty-aware",
        "gene"
    )
)
summary_df1$type3 <- factor(
    summary_df1$type3,
    levels = c("Lead eVariant", "All eVariants", "coloc genes", "All eGenes")
)

summary_df1$type1 <- factor(
    summary_df1$type1,
    levels = c("consistent", "inconsistent", "inconclusive")
)

p1 <- ggplot(
    summary_df1[summary_df1$type3 == "Lead eVariant", ],
    aes(type1, count / 1000, fill = type1)
) +
    geom_col(width = 0.8) +
    facet_grid(
        tissue ~ type2,
        scales = "free",
        axes = "all_y",
        axis.labels = "margins"
    ) +
    theme_pub() +
    scale_fill_manual(
        values = c(
            "consistent" = "#ddbf93",
            "inconsistent" = "#af5543",
            "inconclusive" = "#b6b7b7"
        )
    ) +
    labs(x = "", y = "Number of eVariants (*1000)") +
    theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        legend.position = "na"
    )

p2 <- ggplot(
    summary_df1[summary_df1$type3 != "Lead eVariant", ],
    aes(type1, count / 1000, fill = type1)
) +
    geom_col(width = 0.8) +
    facet_grid(
        tissue ~ type3,
        scales = "free_y",
        axes = "all_y",
        axis.labels = "margins"
    ) +
    theme_pub() +
    scale_fill_manual(
        values = c(
            "consistent" = "#ddbf93",
            "inconsistent" = "#af5543",
            "inconclusive" = "#b6b7b7"
        )
    ) +
    labs(x = "", y = "Number of eGenes (*1000)") +
    theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        legend.position = "na"
    )

p1 + p2 + plot_layout(guides = "collect", widths = c(2, 1))
