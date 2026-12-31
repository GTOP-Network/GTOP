#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || any(!nzchar(args))) {
    stop("Usage: Rscript finemapping_QTL_GTOP_LD.R QTLTYPE TISSUENAME GENENAME")
}

qtl_type <- tolower(args[1L])
tissue_name <- args[2L]
gene_name <- args[3L]

message("xQTL: ", qtl_type, " / ", tissue_name, " / ", gene_name)
message("LD reference panel: GTOP")

# Load and quality-control the per-gene xQTL summary statistics.
qtl_path <- file.path(
    "/lustre/home/tzhang/2026-05-07-gtop_xqtl-Project/xqtl_atlas/gtop",
    qtl_type,
    "06_nominal_slim",
    "split",
    tissue_name,
    paste0(gene_name, ".txt.gz")
)
if (!file.exists(qtl_path)) {
    stop("xQTL input file not found: ", qtl_path)
}
qtl_data <- fread(qtl_path)
required_cols <- c(
    "variant_id",
    "chr_pos_ref_alt",
    "beta",
    "se",
    "p_value",
    "N"
)
missing_cols <- setdiff(required_cols, names(qtl_data))
if (length(missing_cols) > 0L) {
    stop(
        "Missing required xQTL columns: ",
        paste(missing_cols, collapse = ", ")
    )
}

message("Number of SNPs before QC: ", nrow(qtl_data))
qtl_data[, rsid := sub("_b38$", "", trimws(as.character(variant_id)))]
qtl_data[, variant_id := trimws(as.character(chr_pos_ref_alt))]
qtl_data[
    is.na(rsid) | !nzchar(rsid),
    rsid := sub("_b38$", "", chr_pos_ref_alt)
]
qtl_data[, varbeta := se^2]
qtl_data <- qtl_data[
    is.finite(beta) &
        is.finite(se) &
        se > 0 &
        is.finite(varbeta) &
        varbeta > 0 &
        is.finite(p_value) &
        p_value >= 0 &
        p_value <= 1 &
        is.finite(N) &
        N > 1 &
        !is.na(variant_id) &
        nzchar(variant_id)
]
duplicate_rows <- duplicated(qtl_data$variant_id)
if (any(duplicate_rows)) {
    warning("Removing duplicated variant IDs: ", sum(duplicate_rows))
}
qtl_data <- qtl_data[!duplicate_rows]
if (nrow(qtl_data) < 2L) {
    stop("Insufficient xQTL SNPs after QC.")
}
message("Number of SNPs after QC: ", nrow(qtl_data))

coordinate_ids <- qtl_data$chr_pos_ref_alt
coordinate_ids <- coordinate_ids[
    !is.na(coordinate_ids) & grepl("_", coordinate_ids)
]
chromosomes <- unique(sub("_.*$", "", coordinate_ids))
if (length(chromosomes) != 1L || !nzchar(chromosomes[1L])) {
    stop("Expected one chromosome in chr_pos_ref_alt after QC.")
}
chr_name <- chromosomes[1L]
message("Chromosome: ", chr_name)

# Read the GTOP panel's sample count and limit PLINK to SNPs in the BIM.
bfile_path <- sprintf(
    "/lustre/home/tzhang/src/GTOP_hg38/splitbychr/gtop_snv.maf05.%s",
    chr_name
)
plink_bin <- "/lustre/home/tzhang/src/bin/plink"
if (!file.exists(plink_bin)) {
    stop("PLINK binary not found: ", plink_bin)
}
panel_files <- paste0(bfile_path, c(".bed", ".bim", ".fam"))
missing_files <- panel_files[!file.exists(panel_files)]
if (length(missing_files) > 0L) {
    stop(
        "PLINK reference files missing: ",
        paste(missing_files, collapse = ", ")
    )
}

n_ld <- nrow(fread(paste0(bfile_path, ".fam"), header = FALSE))
if (n_ld < 2L) {
    stop("Invalid LD reference sample size: ", n_ld)
}
message("LD reference sample size: ", n_ld)

bim_ids <- fread(
    paste0(bfile_path, ".bim"),
    header = FALSE,
    select = 2L,
    colClasses = "character"
)[[1L]]
qtl_data <- qtl_data[variant_id %in% bim_ids]
if (nrow(qtl_data) < 2L) {
    stop("Insufficient xQTL SNPs overlapping the BIM file.")
}
message("Number of SNPs overlapping BIM: ", nrow(qtl_data))

# Compute signed LD and put the association statistics in LD order.
ld <- tryCatch(
    as.matrix(ieugwasr::ld_matrix(
        variants = qtl_data$variant_id,
        bfile = bfile_path,
        plink_bin = plink_bin,
        with_alleles = FALSE
    )),
    error = function(e) {
        stop("LD matrix computation failed: ", conditionMessage(e))
    }
)
if (is.null(rownames(ld)) || is.null(colnames(ld))) {
    stop("Missing SNP names in LD matrix.")
}
if (
    anyDuplicated(rownames(ld)) ||
        anyDuplicated(colnames(ld)) ||
        !setequal(rownames(ld), colnames(ld))
) {
    stop(
        "LD matrix row and column SNP names must identify the same unique SNPs."
    )
}

# Remove SNPs responsible for missing LD values.
while (any(!is.finite(ld))) {
    bad_counts <- rowSums(!is.finite(ld)) +
        colSums(!is.finite(ld))

    drop_idx <- which.max(bad_counts)

    message("Removing SNP: ", rownames(ld)[drop_idx])

    ld <- ld[-drop_idx, -drop_idx, drop = FALSE]

    if (nrow(ld) < 2L) {
        stop("Insufficient SNPs after LD QC.")
    }
}

common_snps <- intersect(rownames(ld), qtl_data$variant_id)
if (length(common_snps) < 2L) {
    stop("Insufficient xQTL SNPs overlapping the LD matrix.")
}
qtl_data <- qtl_data[match(common_snps, variant_id)]
ld <- ld[common_snps, common_snps, drop = FALSE]
stopifnot(
    identical(qtl_data$variant_id, rownames(ld)),
    identical(rownames(ld), colnames(ld))
)
message("Number of SNPs in final LD matrix: ", length(common_snps))

# Use a scalar xQTL sample size for the retained SNPs.
n_qtl <- round(median(qtl_data$N))
if (uniqueN(qtl_data$N) > 1L) {
    warning(
        "xQTL sample size varies across SNPs. Using rounded median N = ",
        n_qtl,
        " (range ",
        min(qtl_data$N),
        "-",
        max(qtl_data$N),
        ")."
    )
}
message("xQTL sample size: ", n_qtl)

qtl_data[,
    c("chrom", "position") := tstrsplit(
        variant_id,
        "_",
        fixed = TRUE,
        keep = 1:2
    )
]

qtl_data[, position := as.integer(position)]

d2 <- list(
    beta = qtl_data$beta,
    varbeta = qtl_data$varbeta,
    pval = qtl_data$p_value,
    snp = qtl_data$variant_id,
    rsid = qtl_data$rsid,
    LD = ld,
    N = n_qtl,
    type = "quant",
    sdY = 1,
    chrom = qtl_data$chrom,
    position = qtl_data$position
)

# Keep the saved objects compatible with existing xQTL consumers.
fm_prefix <- sprintf(
    "input/finemapping_QTL_GTOP/%s/%s/%s",
    qtl_type,
    tissue_name,
    gene_name
)

dir.create(
    dirname(fm_prefix),
    recursive = TRUE,
    showWarnings = FALSE
)

s2 <- NULL

# Use the original GTOP fit settings for finite-reference and mismatch correction.
s2 <- tryCatch(
    coloc::runsusie(
        d2,
        maxit = 1000,
        repeat_until_convergence = FALSE,
        estimate_residual_variance = FALSE
    ),
    error = function(e) {
        message("SuSiE failed: ", conditionMessage(e))
        NULL
    }
)


d2$LD <- NULL

if (is.null(s2) || !isTRUE(s2$converged)) {
    status <- "noConverged"
    save(
        d2,
        file = paste0(fm_prefix, ".noConverged.RData")
    )
} else if (length(s2$sets$cs) == 0L) {
    status <- "noCS"
    save(
        d2,
        file = paste0(fm_prefix, ".noCS.RData")
    )
} else {
    status <- "finemapping"
    save(
        s2,
        d2,
        file = paste0(fm_prefix, ".finemapping.RData")
    )
}
