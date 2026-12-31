#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(data.table)
    library(ieugwasr)
    library(susieR)
    library(coloc)
    library(ggplot2)
})

# ============================================================
# 0. Parse command-line arguments
# ============================================================

argvs <- commandArgs(trailingOnly = TRUE)

if (length(argvs) != 5L) {
    stop(
        "Usage: Rscript script.R ",
        "GWASNAME CHRNAME SENTINELSNP LOCISTART LOCIEND"
    )
}

GWASNAME <- as.character(argvs[1])
CHRNAME <- as.character(argvs[2])
SENTINELSNP <- as.character(argvs[3])
LOCISTART <- as.numeric(argvs[4])
LOCIEND <- as.numeric(argvs[5])

if (
    !is.finite(LOCISTART) ||
        !is.finite(LOCIEND) ||
        LOCISTART > LOCIEND
) {
    stop("Invalid locus coordinates.")
}

message("GWAS: ", GWASNAME)
message("Chromosome: ", CHRNAME)
message("Sentinel SNP: ", SENTINELSNP)
message("Locus: ", LOCISTART, "-", LOCIEND)

# ============================================================
# 1. Load GWAS trait type
# ============================================================

gwas_qtype_file <- "input/GWAS_qtype.txt"

if (!file.exists(gwas_qtype_file)) {
    stop("GWAS_qtype.txt file not found.")
}

gwas_qtype_df <- fread(gwas_qtype_file)

gwas_qtype <- unique(
    gwas_qtype_df[GWAS_name == GWASNAME, Type]
)

if (
    length(gwas_qtype) != 1L ||
        !gwas_qtype %in% c("quant", "cc")
) {
    stop("Invalid or missing GWAS trait type: ", GWASNAME)
}

message("GWAS trait type: ", gwas_qtype)

# ============================================================
# 2. Read and filter GWAS summary statistics
# ============================================================

gwas_input_path <- sprintf(
    paste0(
        "output/gwas_harmonized/by_chr/",
        "%s/GWAS_%s_%s_COLOC.txt.gz"
    ),
    GWASNAME,
    GWASNAME,
    CHRNAME
)

if (!file.exists(gwas_input_path)) {
    stop("GWAS input file not found: ", gwas_input_path)
}

gwas_data <- fread(gwas_input_path)

required_cols <- c(
    "chr",
    "position",
    "se",
    "beta",
    "maf",
    "p-value",
    "rsid",
    "variant_id",
    "N"
)

missing_cols <- setdiff(required_cols, names(gwas_data))

if (length(missing_cols) > 0L) {
    stop(
        "Missing required GWAS columns: ",
        paste(missing_cols, collapse = ", ")
    )
}

# Extract locus

gwas_loci_data <- gwas_data[
    position >= LOCISTART &
        position <= LOCIEND
]
gwas_loci_data$P <- as.numeric(gwas_loci_data$`p-value`)

message(
    "Number of SNPs before QC: ",
    nrow(gwas_loci_data)
)

# Filter invalid summary statistics

gwas_loci_data <- gwas_loci_data[
    is.finite(beta) &
        is.finite(se) &
        se > 0 &
        is.finite(maf) &
        maf > 0 &
        maf <= 0.5 &
        is.finite(P) &
        P >= 0 &
        P <= 1 &
        is.finite(N) &
        N > 1 &
        !is.na(variant_id) &
        nzchar(variant_id)
]

# Remove duplicated variant IDs

n_duplicates <- sum(
    duplicated(gwas_loci_data$variant_id)
)

if (n_duplicates > 0L) {
    warning(
        "Removing duplicated variant IDs: ",
        n_duplicates
    )
}

gwas_loci_data <- gwas_loci_data[
    !duplicated(variant_id)
]

# Calculate variance of effect sizes

gwas_loci_data[, varbeta := se^2]

if (nrow(gwas_loci_data) < 2L) {
    stop("Insufficient GWAS SNPs after QC.")
}

message(
    "Number of SNPs after QC: ",
    nrow(gwas_loci_data)
)

rm(gwas_data)

# ============================================================
# 3. Configure 1000G EAS LD reference panel
# ============================================================

bfile_path <- sprintf(
    paste0(
        "data/",
        "1000G_EAS_hg38/splitbychr/",
        "1000G.EAS.maf01.%s"
    ),
    CHRNAME
)

plink_bin <- "src/bin/plink"

if (!file.exists(plink_bin)) {
    stop("PLINK binary not found: ", plink_bin)
}

if (
    !all(file.exists(
        paste0(bfile_path, c(".bed", ".bim", ".fam"))
    ))
) {
    stop("PLINK reference files missing: ", bfile_path)
}

# Determine reference panel sample size

N_LD <- nrow(
    fread(
        paste0(bfile_path, ".fam"),
        header = FALSE
    )
)

if (N_LD < 2L) {
    stop("Invalid LD reference sample size.")
}

message("LD reference sample size: ", N_LD)

# Read BIM file

bim_data <- fread(
    paste0(bfile_path, ".bim"),
    header = FALSE
)

setnames(
    bim_data,
    c("chr", "variant_id", "cm", "position", "A1", "A2")
)

# Keep SNPs available in the reference panel

gwas_loci_data <- gwas_loci_data[
    variant_id %in% bim_data$variant_id
]

if (nrow(gwas_loci_data) < 2L) {
    stop("Insufficient overlapping SNPs with BIM file.")
}

message(
    "Number of SNPs overlapping BIM: ",
    nrow(gwas_loci_data)
)

# ============================================================
# 4. Compute signed LD matrix
# ============================================================

GWAS_EAS_ld <- tryCatch(
    {
        ieugwasr::ld_matrix(
            variants = gwas_loci_data$variant_id,
            bfile = bfile_path,
            plink_bin = plink_bin,
            with_alleles = FALSE
        )
    },
    error = function(e) {
        stop(
            "LD matrix computation failed: ",
            conditionMessage(e)
        )
    }
)

GWAS_EAS_ld <- as.matrix(GWAS_EAS_ld)

if (
    is.null(rownames(GWAS_EAS_ld)) ||
        is.null(colnames(GWAS_EAS_ld))
) {
    stop("Missing SNP names in LD matrix.")
}

# Identify overlapping SNPs

common_snps <- intersect(
    rownames(GWAS_EAS_ld),
    gwas_loci_data$variant_id
)

if (length(common_snps) < 2L) {
    stop("Insufficient overlapping SNPs with LD matrix.")
}

# Match GWAS SNP order to LD matrix

gwas_loci_data_sub <- gwas_loci_data[
    match(common_snps, variant_id)
]

GWAS_EAS_ld_sub <- GWAS_EAS_ld[
    common_snps,
    common_snps,
    drop = FALSE
]

# Check SNP alignment

stopifnot(
    identical(
        gwas_loci_data_sub$variant_id,
        rownames(GWAS_EAS_ld_sub)
    ),
    identical(
        rownames(GWAS_EAS_ld_sub),
        colnames(GWAS_EAS_ld_sub)
    ),
    !anyDuplicated(common_snps)
)

# Check LD matrix quality

if (!all(is.finite(GWAS_EAS_ld_sub))) {
    stop("LD matrix contains NA, NaN or Inf values.")
}

if (
    !isSymmetric(
        GWAS_EAS_ld_sub,
        tol = 1e-6
    )
) {
    stop("LD matrix is not symmetric.")
}

if (any(abs(diag(GWAS_EAS_ld_sub) - 1) > 1e-6)) {
    stop("Invalid diagonal elements in LD matrix.")
}

if (any(abs(GWAS_EAS_ld_sub) > 1 + 1e-6)) {
    stop("Invalid correlation coefficients in LD matrix.")
}

message(
    "Number of SNPs in final LD matrix: ",
    length(common_snps)
)

message(
    "LD matrix dimensions: ",
    paste(dim(GWAS_EAS_ld_sub), collapse = " x ")
)

rm(GWAS_EAS_ld)

# ============================================================
# 5. Construct coloc dataset
# ============================================================
N_GWAS <- median(gwas_loci_data_sub$N)

if (uniqueN(gwas_loci_data_sub$N) > 1L) {
    warning(
        "GWAS sample size varies across SNPs. ",
        "Using median N = ",
        N_GWAS,
        "; range = ",
        min(gwas_loci_data_sub$N),
        "-",
        max(gwas_loci_data_sub$N)
    )
}

N_GWAS <- round(N_GWAS)

message("GWAS sample size: ", N_GWAS)

d1_raw <- list(
    beta = gwas_loci_data_sub$beta,
    varbeta = gwas_loci_data_sub$varbeta,
    MAF = gwas_loci_data_sub$maf,
    pvalues = gwas_loci_data_sub$P,
    snp = gwas_loci_data_sub$variant_id,
    rsid = gwas_loci_data_sub$rsid,
    LD = GWAS_EAS_ld_sub,
    N = N_GWAS,
    type = gwas_qtype,
    chrom = gwas_loci_data_sub$chr,
    position = gwas_loci_data_sub$position
)

# ============================================================
# 6. Create output directories
# ============================================================

fm_prefix <- sprintf(
    "input/finemapping_GWAS_1KGP_EAS/%s_%s",
    GWASNAME,
    SENTINELSNP
)

fm_unfiltered_prefix <- sprintf(
    "input/finemapping_GWAS_1KGP_EAS/unfiltered/%s_%s",
    GWASNAME,
    SENTINELSNP
)

kriging_prefix <- sprintf(
    "input/finemapping_GWAS_1KGP_EAS/kriging_rss/%s_%s",
    GWASNAME,
    SENTINELSNP
)

dir.create(
    dirname(fm_prefix),
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    dirname(fm_unfiltered_prefix),
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    dirname(kriging_prefix),
    recursive = TRUE,
    showWarnings = FALSE
)


# ============================================================
# 7. fine-mapping without filtering
# ============================================================
s1_raw <- tryCatch(
    {
        coloc::runsusie(
            d1_raw,
            maxit = 1000,
            repeat_until_convergence = FALSE,
            R_finite = N_LD,
            R_mismatch = "eb",
            estimate_residual_variance = FALSE
        )
    },
    error = function(e) {
        message("SuSiE failed: ", conditionMessage(e))
        NULL
    }
)

# ============================================================
# 8. Kriging RSS diagnostic
# ============================================================

condz_in <- tryCatch(
    {
        susieR::kriging_rss(
            z = d1_raw$beta / sqrt(d1_raw$varbeta),
            R = d1_raw$LD,
            n = d1_raw$N
        )
    },
    error = function(e) {
        message("Kriging RSS failed: ", conditionMessage(e))
        NULL
    }
)

if (
    is.null(condz_in) ||
        is.null(condz_in$conditional_dist)
) {
    stop("Kriging RSS failed: conditional_dist is missing.")
}

condz_in_df <- as.data.table(condz_in$conditional_dist)
condz_in_df[, snp := d1_raw$snp]

condz_in_df$pvalue <- 2 * pnorm(-abs(condz_in_df$z_std_diff))
condz_in_df$p_adj <- p.adjust(condz_in_df$pvalue, method = "bonferroni")
condz_in_df$index1 <- condz_in_df$p_adj < 0.05

setcolorder(
    condz_in_df,
    c("snp", setdiff(names(condz_in_df), "snp"))
)

fwrite(
    condz_in_df,
    file = paste0(kriging_prefix, ".txt.gz"),
    sep = "\t"
)

outlier_variants <- condz_in_df$snp[condz_in_df$index1]

message(
    "Number of Outlier Variants: ",
    sum(gwas_loci_data_sub$variant_id %in% outlier_variants)
)

gwas_loci_data_sub <- gwas_loci_data_sub[
    !gwas_loci_data_sub$variant_id %in% outlier_variants,
]
GWAS_EAS_ld_sub <- GWAS_EAS_ld_sub[
    gwas_loci_data_sub$variant_id,
    gwas_loci_data_sub$variant_id,
    drop = FALSE
]

d1 <- list(
    beta = gwas_loci_data_sub$beta,
    varbeta = gwas_loci_data_sub$varbeta,
    MAF = gwas_loci_data_sub$maf,
    pvalues = gwas_loci_data_sub$P,
    snp = gwas_loci_data_sub$variant_id,
    rsid = gwas_loci_data_sub$rsid,
    LD = GWAS_EAS_ld_sub,
    N = N_GWAS,
    type = gwas_qtype,
    chrom = gwas_loci_data_sub$chr,
    position = gwas_loci_data_sub$position
)


# ============================================================
# 9. Save unfiltered data
# ============================================================

d1_raw$LD <- NULL

if (is.null(s1_raw) || !isTRUE(s1_raw$converged)) {
    status <- "noConverged"
    save(
        d1_raw,
        file = paste0(fm_unfiltered_prefix, ".noConverged.RData")
    )
} else if (length(s1_raw$sets$cs) == 0L) {
    status <- "noCS"
    save(
        d1_raw,
        file = paste0(fm_unfiltered_prefix, ".noCS.RData")
    )
} else {
    status <- "finemapping"
    save(
        s1_raw,
        d1_raw,
        file = paste0(fm_unfiltered_prefix, ".finemapping.RData")
    )
}

message("Current status: ", status)

# ============================================================
# 10. Run SuSiE fine-mapping
# ============================================================

s1 <- tryCatch(
    {
        coloc::runsusie(
            d1,
            maxit = 1000,
            repeat_until_convergence = FALSE,
            R_finite = N_LD,
            R_mismatch = "eb",
            estimate_residual_variance = FALSE
        )
    },
    error = function(e) {
        message("SuSiE failed: ", conditionMessage(e))
        NULL
    }
)

# Remove LD matrix to reduce output file size
d1$LD <- NULL

if (is.null(s1) || !isTRUE(s1$converged)) {
    status <- "noConverged"
    save(
        d1,
        file = paste0(fm_prefix, ".noConverged.RData")
    )
} else if (length(s1$sets$cs) == 0L) {
    status <- "noCS"
    save(
        d1,
        file = paste0(fm_prefix, ".noCS.RData")
    )
} else {
    status <- "finemapping"
    save(
        s1,
        d1,
        file = paste0(fm_prefix, ".finemapping.RData")
    )
}

message("Final status: ", status)
