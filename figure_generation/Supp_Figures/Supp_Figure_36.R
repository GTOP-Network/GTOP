#===============================================#
# Assessment of eQTL sharing between GTOP and GTEx #
# Supp-Figure-36#
#===============================================#

library(tidyverse)
library(data.table)
library(patchwork)
library(ggrastr)

setwd(
    "/path/to/GTOP_code/supp/supp_fig36"
)


## Panel A
color_df <- fread(
    "/path/to/GTOP_code/supp/supp_fig41.Figure.S27-SV-finemap-example-SIGIRR/input/GMTiP_tissue_code_and_colors.csv"
)
color_vec <- paste0("#", color_df$Tissue_Color_Code)
names(color_vec) <- color_df$Tissue

count_df <- fread("input/Fig36a_data.txt")

ggplot(
    count_df,
    aes(type, value, fill = type)
) +
    geom_boxplot() +
    geom_point(
        aes(group = tissue, color = tissue),
        position = position_dodge(width = 0.4)
    ) +
    scale_color_manual(values = color_vec) +
    geom_line(
        aes(group = tissue, color = tissue),
        position = position_dodge(width = 0.4),
        alpha = 0.5
    ) +
    labs(x = "", y = "Proportion of portable eQTLs") +
    ggpubr::stat_compare_means(
        comparisons = list(c("raw", "sample_size+MAF")),
        method = "t.test",
        paired = T
    ) +
    scale_fill_manual(values = c("#6874b4", "#e9bd76"))


## Panel B
calc_accuracy <- function(pred_sig, observed_sig) {
    mean(pred_sig == observed_sig)
}

plot_portability <- function(
    df,
    xvar,
    yvar,
    class_var,
    tissue,
    xlab,
    ylab,
    accuracy,
    xlim = c(0, 100),
    ylim = c(0, 100)
) {
    ggplot(
        df,
        aes(x = .data[[xvar]], y = .data[[yvar]])
    ) +
        rasterise(
            geom_point(
                aes(color = .data[[class_var]]),
                size = 1,
                alpha = 0.7
            ),
            dpi = 600
        ) +
        scale_color_manual(
            values = c(
                "Both Significant" = "#3b52a7",
                "Predicted Only" = "#bd5a45",
                "Observed Only" = "#e7c798",
                "Neither Significant" = "#18c4c2"
            )
        ) +
        coord_cartesian(
            xlim = xlim,
            ylim = ylim,
            expand = FALSE
        ) +
        scale_x_continuous(
            breaks = seq(xlim[1], xlim[2], length.out = 5)
        ) +
        scale_y_continuous(
            breaks = seq(ylim[1], ylim[2], length.out = 5)
        ) +
        theme_classic() +
        theme(
            axis.text = element_text(color = "black"),
            axis.ticks = element_line(color = "black"),
            legend.position = "none",
            plot.title = element_text(face = "bold")
        ) +
        labs(
            title = tissue,
            x = xlab,
            y = ylab
        ) +
        annotate(
            "text",
            x = xlim[1] + diff(xlim) * 0.98,
            y = ylim[1] + diff(ylim) * 0.05,
            label = sprintf(
                "Accuracy: %.1f%%",
                accuracy * 100
            ),
            hjust = 1,
            size = 3.5
        )
}

portable_info_list <- readRDS("input/Fig36b_data.rds")

df <- portable_info_list[["Adrenal_Gland"]]$data

# Unadjusted prediction
p1 <- plot_portability(
    df = df,
    xvar = "minus_log10p_gtex",
    yvar = "minus_log10p_raw",
    class_var = "raw_type",
    tissue = "Unadjusted",
    xlab = expression(GTEx ~ -log[10](P)),
    ylab = expression(GTOP ~ -log[10](P)),
    accuracy = calc_accuracy(
        df$raw_pred_sig,
        df$replication_sig
    )
)

# Sample size and MAF-adjusted prediction
p2 <- plot_portability(
    df = df,
    xvar = "minus_log10p_gtex",
    yvar = "minus_log10p_pred3",
    class_var = "n_maf_type",
    tissue = "Sample size + MAF",
    xlab = expression(GTEx ~ -log[10](P)),
    ylab = expression(GTOP ~ -log[10](P)),
    accuracy = calc_accuracy(
        df$n_maf_sig,
        df$replication_sig
    )
)

# Combine plots
(p1 | p2)


### Panel C
library(ggrepel)

df <- data.frame(
    ID = c("FDR", "ratio_wc", "ratio_mash", "ratio_ua", "coloc", "FDR gene"),
    Original = c(0.723, 0.703, 0.770, 0.398, 0.586, 0.790) * 100,
    Adjusted = c(0.714, 0.697, 0.765, 0.394, 0.582, 0.786) * 100
)

ggplot(df, aes(x = Original, y = Adjusted)) +
    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed",
        colour = "grey60"
    ) +
    geom_point(size = 3, colour = "#262c33") +
    geom_text_repel(
        aes(label = ID),
        size = 3.5,
        box.padding = 0.5,
        point.padding = 0.3,
        min.segment.length = 0,
        segment.colour = "grey60",
        segment.size = 0.3,
        max.overlaps = Inf,
        seed = 123
    ) +
    coord_equal(
        xlim = c(35, 85),
        ylim = c(35, 85)
    ) +
    labs(
        x = "Original QTL sharing (%)",
        y = "Adjusted QTL sharing (%)"
    ) +
    theme_classic(base_size = 12)
