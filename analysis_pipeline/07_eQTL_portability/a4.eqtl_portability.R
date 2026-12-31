#!/usr/bin/env Rscript

# ==============================================================================
# eQTL protablility
# ==============================================================================

#%% ------------------------ 0. prepare files (packages, input files, output files)
suppressPackageStartupMessages({
    library(data.table)
    library(tidyverse)
    library(patchwork)
    library(ggrastr)
})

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

#%% ------------------------ 1. Load QTL
tissue_link <- fread("/path/to/input/gtop_gtex_tissues.txt")

portability_info_list <- lapply(
    1:nrow(tissue_link),
    function(row_index) {
        gtop_tissue <- tissue_link$GTOP_tissue[row_index]
        tmp_data <- readRDS(sprintf(
            "/path/to/output/data/snv_eqtl/portability/%s.rds",
            gtop_tissue
        ))
        return(tmp_data)
    }
)
names(portability_info_list) <- tissue_link$GTOP_tissue

portable_summary <- rbindlist(lapply(portability_info_list, function(x) {
    x[[2]]
}))

summary_df1 <- portable_summary |>
    group_by(tissue, type2, type3) |>
    mutate(all_count = sum(count)) |>
    mutate(ratio = count / all_count)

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
summary_df1$tissue <- factor(
    summary_df1$tissue,
    levels = tissue_link$GTOP_tissue
)

summary_df1$type1 <- factor(
    summary_df1$type1,
    levels = c("consistent", "inconsistent", "inconclusive")
)

summary_df1[summary_df1$type1 == "consistent", ] %>%
    group_by(type2, type3) %>%
    summarise(mean_ratio = mean(ratio, na.rm = T))

#   type2                   type3         mean_ratio
#   <fct>                   <fct>              <dbl>
# 1 FDR                     Lead eVariant      0.723
# 2 ratio_wc           Lead eVariant      0.703
# 3 ratio_mash              Lead eVariant      0.770
# 4 ratio_uncertainty-aware Lead eVariant      0.398
# 5 gene                    coloc genes        0.586
# 6 gene                    All eGenes         0.790

#%% ------------------------ 2. eQTL portability (GTOP)
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrastr)

# Genotype variance
calc_var_x <- function(maf) {
    2 * maf * (1 - maf)
}

# Calculate -log10(P) from beta and SE
calc_minus_log10p <- function(beta, se) {
    z <- beta / se

    -(log(2) + pnorm(-abs(z), log.p = TRUE)) / log(10)
}

# Classify predicted and observed significance
add_classification <- function(pred_sig, observed_sig) {
    case_when(
        pred_sig & observed_sig ~ "Both Significant",
        pred_sig & !observed_sig ~ "Predicted Only",
        !pred_sig & observed_sig ~ "Observed Only",
        !pred_sig & !observed_sig ~ "Neither Significant",
        TRUE ~ NA_character_
    )
}

# Calculate prediction accuracy
calc_accuracy <- function(pred_sig, observed_sig) {
    mean(pred_sig == observed_sig)
}

# Count QTLs in each quadrant
count_quadrants <- function(class_vec) {
    tibble(class = class_vec) %>%
        filter(!is.na(class)) %>%
        count(class, name = "n") %>%
        complete(
            class = c(
                "Both Significant",
                "Predicted Only",
                "Observed Only",
                "Neither Significant"
            ),
            fill = list(n = 0)
        )
}

# Generate annotation data
make_annotation_df <- function(class_vec, accuracy) {
    cnt <- count_quadrants(class_vec)

    tp <- cnt$n[cnt$class == "Both Significant"]
    fp <- cnt$n[cnt$class == "Predicted Only"]
    fn <- cnt$n[cnt$class == "Observed Only"]
    tn <- cnt$n[cnt$class == "Neither Significant"]

    tibble(
        label = c(
            "Exp. Port.",
            "Exp. Non-Port.",
            sprintf("Proportion: %.2f", accuracy)
        ),
        non_port = c(fp, tn, NA_real_),
        port = c(tp, fn, NA_real_)
    )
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


portable_info_list <- lapply(
    seq_len(nrow(tissue_link)),
    function(i) {
        tissue <- tissue_link$GTOP_tissue[i]

        # Select lead GTOP QTLs
        df <- portability_info_list[[tissue]]$portability_df %>%
            dplyr::filter(
                lead_gtop == "Yes",
                is.finite(gtop_beta),
                is.finite(gtex_beta),
                is.finite(gtop_se),
                is.finite(gtex_se),
                gtop_se > 0,
                gtex_se > 0,
                gtop_maf > 0,
                gtop_maf < 1,
                gtex_maf > 0,
                gtex_maf < 1,
                is.finite(gtop_n),
                is.finite(gtex_n),
                gtop_n > 0,
                gtex_n > 0,
                between(gtop_p_value, 0, 1),
                between(gtex_p_value, 0, 1),
                gtex_threshold > 0,
                gtex_threshold <= 1
            ) %>%
            mutate(
                var_x_d = calc_var_x(gtop_maf),
                var_x_r = calc_var_x(gtex_maf)
            )

        if (nrow(df) == 0) {
            stop(paste("No valid QTLs found for:", tissue))
        }

        # Predict GTEx significance
        df <- df %>%
            mutate(
                # Observed -log10(P)
                minus_log10p_raw = -log10(gtop_p_value),
                minus_log10p_gtex = -log10(gtex_p_value),

                # Prediction using sample size only
                se_pred1 = gtop_se *
                    sqrt(gtop_n / gtex_n),

                minus_log10p_pred1 = calc_minus_log10p(
                    gtop_beta,
                    se_pred1
                ),

                # Prediction using MAF only
                se_pred2 = gtop_se *
                    sqrt(var_x_d / var_x_r),

                minus_log10p_pred2 = calc_minus_log10p(
                    gtop_beta,
                    se_pred2
                ),

                # Prediction using sample size and MAF
                se_pred3 = gtop_se *
                    sqrt(
                        (gtop_n / gtex_n) *
                            (var_x_d / var_x_r)
                    ),

                minus_log10p_pred3 = calc_minus_log10p(
                    gtop_beta,
                    se_pred3
                ),

                # GTEx significance threshold
                minus_log10p_threshold = -log10(gtex_threshold)
            )

        # --------------------------------------------------
        # Observed and predicted significance
        # All predictions use GTEx significance thresholds
        # --------------------------------------------------

        df <- df %>%
            mutate(
                # Observed significance in GTEx
                replication_sig = gtex_p_value < gtex_threshold,

                # Unadjusted prediction
                raw_pred_sig = gtop_p_value < gtex_threshold,

                # Prediction using MAF only
                maf_sig = minus_log10p_pred2 > minus_log10p_threshold,

                # Prediction using sample size only
                n_sig = minus_log10p_pred1 > minus_log10p_threshold,

                # Prediction using sample size and MAF
                n_maf_sig = minus_log10p_pred3 > minus_log10p_threshold
            )

        # --------------------------------------------------
        # Classification
        # --------------------------------------------------

        df <- df %>%
            mutate(
                raw_type = add_classification(
                    raw_pred_sig,
                    replication_sig
                ),

                maf_type = add_classification(
                    maf_sig,
                    replication_sig
                ),

                n_type = add_classification(
                    n_sig,
                    replication_sig
                ),

                n_maf_type = add_classification(
                    n_maf_sig,
                    replication_sig
                )
            )

        # --------------------------------------------------
        # Calculate prediction accuracy
        # --------------------------------------------------

        acc_raw_pred <- calc_accuracy(
            df$raw_pred_sig,
            df$replication_sig
        )

        acc_maf <- calc_accuracy(
            df$maf_sig,
            df$replication_sig
        )

        acc_n <- calc_accuracy(
            df$n_sig,
            df$replication_sig
        )

        acc_n_maf <- calc_accuracy(
            df$n_maf_sig,
            df$replication_sig
        )

        # --------------------------------------------------
        # Summary
        # --------------------------------------------------

        summary_df <- tibble(
            tissue = tissue,
            type = c(
                "raw",
                "MAF",
                "sample_size",
                "sample_size+MAF",
                "gtop_n",
                "gtex_n"
            ),
            value = c(
                round(
                    c(
                        acc_raw_pred,
                        acc_maf,
                        acc_n,
                        acc_n_maf
                    ) *
                        100,
                    2
                ),
                df$gtop_n[1],
                df$gtex_n[1]
            )
        )

        list(
            summary = summary_df,
            data = df
        )
    }
)

names(portable_info_list) <- tissue_link$GTOP_tissue

portable_summary_df <- bind_rows(
    lapply(
        portable_info_list,
        function(x) x$summary
    )
)

portable_summary_df


portable_summary_df %>%
    group_by(type) %>%
    summarise(mean_ratio = mean(value, na.rm = T))

#   type            mean_ratio
#   <chr>                <dbl>
# 1 MAF                   75.5
# 2 raw                   72.3
# 3 sample_size+MAF       74.4
