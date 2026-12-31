library(data.table)

# ============================================================
# 1. Input parameters
# ============================================================
argvs <- commandArgs(trailingOnly = TRUE)

gwas_name <- argvs[1]

message("Processing GWAS: ", gwas_name)

output_dir <- "/path/to/output/gwas_harmonized"

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    paste0(output_dir, "/qc"),
    recursive = TRUE,
    showWarnings = FALSE
)

# ============================================================
# 2. Read input data
# ============================================================

gwas_input_data <- fread(
    sprintf(
        "/path/to/data/GWAS_%s.txt.gz",
        gwas_name
    )
)

gwas_input_data$variant_id <- paste0(
    gwas_input_data$chr,
    "_",
    gwas_input_data$position,
    "_",
    gwas_input_data$A2,
    "_",
    gwas_input_data$A1
)

KGP1_variants <- fread(
    paste0(
        "/path/to/data/1000G_EAS_hg38/",
        "1000G.EAS.maf01.bim"
    ),
    header = FALSE,
    select = c(2, 5, 6)
)

setnames(
    KGP1_variants,
    c("rsid", "Alt", "Ref")
)

KGP1_variants[, `:=`(
    Alt = toupper(trimws(Alt)),
    Ref = toupper(trimws(Ref))
)]

KGP1_variants <- unique(KGP1_variants)

if (anyDuplicated(KGP1_variants$rsid) > 0) {
    stop("Conflicting duplicated rsIDs in 1KGP data")
}

gwas_1KGP_data <- merge(
    gwas_input_data,
    KGP1_variants,
    by = "rsid",
    all.x = TRUE,
    sort = FALSE
)

# ============================================================
# 3. Check allele consistency
# ============================================================

gwas_1KGP_data[,
    allele_status := fcase(
        is.na(Ref) | is.na(Alt)                                                                                                         ,
        "not_in_1KGP"                                                                                                                   ,

        A1 %in% c("", "0", ".") | A2 %in% c("", "0", ".") | Ref %in% c("", "0", ".") | Alt %in% c("", "0", ".") | A1 == A2 | Ref == Alt ,
        "invalid_alleles"                                                                                                               ,

        A1 == Alt & A2 == Ref                                                                                                           ,
        "consistent"                                                                                                                    ,

        A1 == Ref & A2 == Alt                                                                                                           ,
        "reversed"                                                                                                                      ,

        default = "mismatch"
    )
]

# ============================================================
# 4. Generate allele consistency report
# ============================================================

allele_report <- gwas_1KGP_data[,
    .(
        N = .N
    ),
    by = allele_status
]

allele_report[, proportion := N / sum(N)]

allele_report[,
    percentage := sprintf(
        "%.4f%%",
        proportion * 100
    )
]

allele_report[, GWAS := gwas_name]

setcolorder(
    allele_report,
    c(
        "GWAS",
        "allele_status",
        "N",
        "proportion",
        "percentage"
    )
)

print(allele_report)


# ============================================================
# 5. Output GWAS data and allele QC report
# ============================================================

# Select output columns
output_data <- gwas_1KGP_data[
    !allele_status %in% c("invalid_alleles", "reversed", "mismatch"),
    .(
        rsid,
        variant_id,
        chr,
        position,
        beta,
        se,
        N,
        `p-value`,
        maf
    )
]

# Sort by chromosome and position
setorder(output_data, chr, position)

fwrite(
    output_data,
    file = file.path(
        output_dir,
        sprintf("GWAS_%s_COLOC.txt.gz", gwas_name)
    ),
    sep = "\t"
)

# ------------------------------------------------------------
# Save chromosome-specific GWAS data
# ------------------------------------------------------------

chr_output_dir <- file.path(
    output_dir,
    "by_chr",
    gwas_name
)

dir.create(
    chr_output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

all_chr <- sort(unique(
    output_data$chr[!is.na(output_data$chr)]
))

for (i in all_chr) {
    chr_data <- output_data[chr == i]

    fwrite(
        chr_data,
        file = file.path(
            chr_output_dir,
            sprintf(
                "GWAS_%s_chr%s_COLOC.txt.gz",
                gwas_name,
                sub("^chr", "", i)
            )
        ),
        sep = "\t"
    )

    message(
        "GWAS: ",
        gwas_name,
        " | Chr: ",
        i,
        " | N variants: ",
        nrow(chr_data)
    )
}
