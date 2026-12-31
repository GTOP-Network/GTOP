#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(data.table)
    library(tidyverse)
})

dir.create("/path/to/output/data/snv_eqtl/portability", recursive = T)

GTOP_lead_info <- fread(
    "/path/to/xqtl_atlas/gtop/snv_eqtl/07_summary/lead_qtl.txt.gz"
)
GTOP_sig_info <- fread(
    "/path/to/xqtl_atlas/gtop/snv_eqtl/07_summary/sig_qtl.txt.gz"
)

GTEx_lead_info <- fread(
    "/path/to/xqtl_atlas/gtexv8_eqtl/07_summary/lead_qtl.txt.gz"
)

tissue_link <- fread("/path/to/input/gtop_gtex_tissues.txt")

argvs <- commandArgs(trailingOnly = TRUE)
row_index <- as.numeric(argvs[1])

gtop_tissue <- tissue_link$GTOP_tissue[row_index]
gtex_tissue <- tissue_link$GTEx_tissue[row_index]

## QTL information of GTOP significant variants in GTEx
gtop_gtex_info <- fread(
    sprintf(
        "/path/to/xqtl_atlas/gtexv8_eqtl/08_gtop_overlap/%s.txt.gz",
        gtop_tissue
    )
)
length(unique(gtop_gtex_info$stable_ensg))
summary(gtop_gtex_info)
gtop_gtex_info <- gtop_gtex_info[!is.na(gtop_gtex_info$gtex_se), ]

GTEx_threshold <- fread(
    sprintf(
        "/path/to/xqtl_atlas/gtexv8_eqtl/03_permutations/%s.txt.gz",
        gtex_tissue
    )
)
GTEx_threshold$stable_ensg <- gsub("\\..+", "", GTEx_threshold$gene_id)
gtop_gtex_info <- merge(
    gtop_gtex_info,
    GTEx_threshold[, .(stable_ensg, gtex_threshold = pval_nominal_threshold)],
    by = "stable_ensg"
)
length(unique(gtop_gtex_info$stable_ensg))

GTOP_lead_variant <- GTOP_lead_info[tissue == gtop_tissue]
GTOP_sig_variant <- GTOP_sig_info[tissue == gtop_tissue]

gtop_gtex_info <- merge(
    gtop_gtex_info,
    GTOP_lead_variant[, .(
        stable_ensg,
        gtop_threshold = pval_nominal_threshold
    )],
    by = "stable_ensg"
)

gtop_gtex_info <- merge(
    gtop_gtex_info,
    GTOP_lead_variant[, .(stable_ensg, chr_pos_ref_alt, lead_gtop = "Yes")],
    by = c("stable_ensg", "chr_pos_ref_alt"),
    all.x = TRUE
)
gtop_gtex_info <- merge(
    gtop_gtex_info,
    GTOP_sig_variant[, .(stable_ensg, chr_pos_ref_alt, sig_gtop = "Yes")],
    by = c("stable_ensg", "chr_pos_ref_alt"),
    all.x = TRUE
)

gtop_gtex_info$lead_gtop[is.na(gtop_gtex_info$lead_gtop)] <- "No"
gtop_gtex_info$sig_gtop[is.na(gtop_gtex_info$sig_gtop)] <- "No"

# ============================================================
# Winner's Curse correction
# Conditional Maximum Likelihood (CML)
# ============================================================

wc_correction <- function(beta, se, alpha) {
    # 1. Check input
    if (
        !is.finite(beta) ||
            !is.finite(se) ||
            !is.finite(alpha) ||
            se <= 0 ||
            alpha <= 0 ||
            alpha >= 1
    ) {
        return(NA_real_)
    }

    # 2. Calculate observed Z-score
    z_obs <- abs(beta / se)

    # 3. Calculate significance threshold
    # Use log.p for numerical stability
    z_crit <- qnorm(
        log(alpha) - log(2),
        lower.tail = FALSE,
        log.p = TRUE
    )

    if (!is.finite(z_obs) || !is.finite(z_crit)) {
        return(NA_real_)
    }

    # 4. Check whether the variant passes the threshold
    if (z_obs < z_crit) {
        return(NA_real_)
    }

    # 5. Numerically stable log-sum-exp
    log_sum_exp <- function(a, b) {
        m <- max(a, b)

        if (!is.finite(m)) {
            return(m)
        }

        m + log(exp(a - m) + exp(b - m))
    }

    # 6. Negative conditional log-likelihood
    neg_loglik <- function(mu) {
        log_p1 <- pnorm(
            mu - z_crit,
            log.p = TRUE
        )

        log_p2 <- pnorm(
            -mu - z_crit,
            log.p = TRUE
        )

        log_selection_prob <- log_sum_exp(
            log_p1,
            log_p2
        )

        log_density <- dnorm(
            z_obs,
            mean = mu,
            sd = 1,
            log = TRUE
        )

        -(log_density - log_selection_prob)
    }

    # 7. Conditional maximum likelihood estimation
    fit <- optimize(
        f = neg_loglik,
        interval = c(0, z_obs),
        tol = 1e-10
    )

    # 8. Convert corrected Z-score back to beta
    beta_corrected <- sign(beta) *
        fit$minimum *
        se

    return(beta_corrected)
}

## Lead eVariant
merged_df1 <- gtop_gtex_info[lead_gtop == "Yes"]

# Winner's Curse correction
merged_df1$gtop_beta_wc <- mapply(
    wc_correction,
    beta = merged_df1$gtop_beta,
    se = merged_df1$gtop_se,
    alpha = merged_df1$gtop_threshold
)

# Absolute effect size difference
merged_df1$wc_difference <-
    abs(merged_df1$gtop_beta) -
    abs(merged_df1$gtop_beta_wc)

# Relative shrinkage
merged_df1$wc_shrinkage <-
    1 -
    abs(merged_df1$gtop_beta_wc) /
        abs(merged_df1$gtop_beta)

# Correction availability
merged_df1$wc_available <-
    is.finite(merged_df1$gtop_beta_wc)

summary(merged_df1$wc_shrinkage)

table(merged_df1$wc_available)

merged_df1$ratio_wc <-
    merged_df1$gtex_beta / merged_df1$gtop_beta_wc

merged_df1$type1 <- dplyr::case_when(
    !is.finite(merged_df1$ratio_wc) ~
        "inconclusive",

    merged_df1$ratio_wc > 0.5 &
        merged_df1$ratio_wc < 2 ~
        "consistent",

    TRUE ~ "inconsistent"
)

## mash results
mash_info <- readRDS(
    "/path/to/output/data/mash/noct_eqtl/top_pairs_lead/m.s_zval.RDS"
)
mash_info <- mash_info$result$PosteriorMean
mash_info <- as.data.frame(mash_info)

beta_se_info <- read.table(
    "/path/to/output/data/mash/noct_eqtl/Strong/strong_beta_se.MashR_input.txt.gz",
    row.names = 1,
    header = T,
    check.names = FALSE
)
all(rownames(mash_info) %in% rownames(beta_se_info))

beta_se_info <- beta_se_info[rownames(mash_info), ]

gtop_name1 <- sprintf("GTOP_%s_slope_se", gtop_tissue)
gtop_name2 <- sprintf("GTOP_%s", gtop_tissue)
gtex_name1 <- sprintf("GTEx_%s_slope_se", gtex_tissue)
gtex_name2 <- sprintf("GTEx_%s", gtex_tissue)

GTOP_beta_value <- beta_se_info[[gtop_name1]] * mash_info[[gtop_name2]]
GTEx_beta_value <- beta_se_info[[gtex_name1]] *
    mash_info[[gtex_name2]]

mash_beta_info <- data.table(
    "stable_ensg" = gsub(".+,", "", rownames(beta_se_info)),
    "chr_pos_ref_alt" = gsub(",.+", "", rownames(beta_se_info)),
    "GTOP_mash_beta" = GTOP_beta_value,
    "GTEx_mash_beta" = GTEx_beta_value
)
merged_df1 <- merge(
    merged_df1,
    mash_beta_info,
    by = c("stable_ensg", "chr_pos_ref_alt")
)

merged_df1$ratio_mash <-
    merged_df1$GTEx_mash_beta /
    merged_df1$GTOP_mash_beta

merged_df1$type2 <- dplyr::case_when(
    !is.finite(merged_df1$ratio_mash) ~
        "inconclusive",

    merged_df1$ratio_mash > 0.5 &
        merged_df1$ratio_mash < 2 ~
        "consistent",

    TRUE ~ "inconsistent"
)

## uncertainty-aware
z <- qnorm(0.975)
merged_df1$ratio_uncertainty <- merged_df1$gtex_beta / merged_df1$gtop_beta
merged_df1$ratio_se <- sqrt(
    merged_df1$gtex_se^2 /
        merged_df1$gtop_beta^2 +
        (merged_df1$gtex_beta^2 * merged_df1$gtop_se^2) /
            merged_df1$gtop_beta^4
)
merged_df1$lowCI <- merged_df1$ratio_uncertainty - z * merged_df1$ratio_se
merged_df1$upCI <- merged_df1$ratio_uncertainty + z * merged_df1$ratio_se

merged_df1$type3 <- dplyr::case_when(
    !is.finite(merged_df1$lowCI) |
        !is.finite(merged_df1$upCI) ~
        "inconclusive",
    merged_df1$lowCI > 0.5 &
        merged_df1$upCI < 2 ~
        "consistent",
    merged_df1$upCI < 0.5 |
        merged_df1$lowCI > 2 ~
        "inconsistent",
    TRUE ~ "inconclusive"
)

# p-value
calc_power <- function(beta, se, alpha) {
    valid <- is.finite(beta) &
        is.finite(se) &
        is.finite(alpha) &
        se > 0 &
        alpha > 0 &
        alpha < 1

    z_crit <- qnorm(
        log(alpha) - log(2),
        lower.tail = FALSE,
        log.p = TRUE
    )

    ncp <- abs(beta / se)

    power <- pnorm(-z_crit - ncp) +
        pnorm(
            z_crit - ncp,
            lower.tail = FALSE
        )

    power[!valid] <- NA_real_

    return(power)
}

merged_df1 <- merged_df1 |>
    mutate(
        power_raw = calc_power(
            beta = gtop_beta,
            se = gtex_se,
            alpha = gtex_threshold
        ),

        power_wc = calc_power(
            beta = gtop_beta_wc,
            se = gtex_se,
            alpha = gtex_threshold
        ),

        replicated = gtex_p_value < gtex_threshold,

        type4 = case_when(
            is.na(replicated) ~
                "inconclusive",

            replicated ~
                "consistent",

            !is.finite(power_wc) ~
                "inconclusive",

            power_wc < 0.8 ~
                "inconclusive",

            TRUE ~
                "inconsistent"
        )
    )

# merged_df1$type4 <- dplyr::case_when(
#     merged_df1$gtex_p_value < merged_df1$gtex_threshold ~ "consistent",
#     TRUE ~ "inconsistent"
# )

# gene
merged_df2 <- gtop_gtex_info[sig_gtop == "Yes"]
merged_df2$type1 <- dplyr::case_when(
    merged_df2$gtop_beta / merged_df2$gtex_beta > 0.5 &
        merged_df2$gtop_beta / merged_df2$gtex_beta < 2 ~ "consistent",
    TRUE ~ "inconsistent"
)
merged_df2$type2 <- dplyr::case_when(
    merged_df2$gtex_p_value < merged_df2$gtex_threshold ~ "consistent",
    TRUE ~ "inconsistent"
)

merged_df3 <- merged_df2 |>
    group_by(stable_ensg) |>
    summarise(sum_count = sum(type2 == "consistent"))

gtop_gtex_info <- gtop_gtex_info[!is.na(gtop_gtex_info$gtop_se), ]
GTEx_info_list <- split(gtop_gtex_info, gtop_gtex_info$stable_ensg)

library(future)
library(future.apply)
library(progressr)
plan(multisession, workers = 20)
handlers(global = TRUE)

with_progress({
    p <- progressor(along = GTEx_info_list)
    GTEx_coloc_info <- future_lapply(
        GTEx_info_list,
        function(tmp_data) {
            D1 <- list(
                snp = tmp_data$chr_pos_ref_alt,
                beta = tmp_data$gtex_beta,
                varbeta = tmp_data$gtex_se^2,
                MAF = tmp_data$gtex_maf,
                N = tmp_data$gtex_n[1],
                type = "quant"
            )
            D2 <- list(
                snp = tmp_data$chr_pos_ref_alt,
                beta = tmp_data$gtop_beta,
                varbeta = tmp_data$gtop_se^2,
                MAF = tmp_data$gtop_maf,
                N = tmp_data$gtop_n[1],
                type = "quant"
            )
            tmp_coloc <- coloc::coloc.abf(
                dataset1 = D1,
                dataset2 = D2,
                p1 = 1e-4,
                p2 = 1e-4,
                p12 = 1e-5
            )
            p()
            tmp_coloc$summary[6]
        },
        future.seed = TRUE
    )
})
plan(sequential)

res_list <- list(
    "portability_df" = gtop_gtex_info,
    "summary_count" = data.frame(
        "tissue" = gtop_tissue,
        "type1" = rep(
            c(
                "consistent",
                "inconsistent",
                "inconclusive"
            ),
            6
        ),
        "type2" = c(
            rep("ratio_wc", 3),
            rep("ratio_mash", 3),
            rep("ratio_uncertainty-aware", 3),
            rep("FDR", 3),
            rep("gene", 6)
        ),
        "type3" = c(
            rep("Lead eVariant", 3),
            rep("Lead eVariant", 3),
            rep("Lead eVariant", 3),
            rep("Lead eVariant", 3),
            rep("All eGenes", 3),
            rep("coloc genes", 3)
        ),
        "count" = c(
            sum(merged_df1$type1 == "consistent"),
            sum(merged_df1$type1 == "inconsistent"),
            sum(merged_df1$type1 == "inconclusive"),
            sum(merged_df1$type2 == "consistent"),
            sum(merged_df1$type2 == "inconsistent"),
            sum(merged_df1$type2 == "inconclusive"),
            sum(merged_df1$type3 == "consistent"),
            sum(merged_df1$type3 == "inconsistent"),
            sum(merged_df1$type3 == "inconclusive"),
            sum(merged_df1$type4 == "consistent"),
            sum(merged_df1$type4 == "inconsistent"),
            sum(merged_df1$type4 == "inconclusive"),
            sum(merged_df3$sum_count > 0),
            sum(merged_df3$sum_count == 0),
            0,
            sum(GTEx_coloc_info > 0.5),
            sum(GTEx_coloc_info <= 0.5),
            0
        )
    )
)
saveRDS(
    res_list,
    sprintf("/path/to/output/data/snv_eqtl/portability/%s.rds", gtop_tissue)
)
