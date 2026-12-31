rm(list=ls())
Sys.setenv(VROOM_CONNECTION_SIZE = 1024 * 1024 * 1024)

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(vroom)
})

# ==========================
# Compare GTEx lead eQTL with EAS/GTOP nominal results
# If GTEx lead variant is missing in EAS,
# use 1KG EAS LD proxy and harmonize effect direction.
#
# Direction:
#   GTEx lead variant -> EAS nominal slope
#
# Assumption:
#   GTEx slope effect allele = ALT in GTEx variant_id
#   EAS/GTOP slope effect allele = ALT in EAS variant_id
# ==========================

# Users must provide their own paths via config.sh and the pipeline entry point.
required_env <- function(name) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value) || startsWith(value, "/path/to/")) {
    stop("Set ", name, " to your own path in config.sh; run via 00.run.sh.")
  }
  value
}

setwd(required_env("QTL_WORKDIR"))

## -----------------------------
## Input paths
## -----------------------------

tissue_info_file <- required_env("TISSUE_INFO_FILE")

## GTEx eGene lead variant files
gtex_egene_dir <- required_env("GTEX_EGENE_DIR")

## EAS/GTOP nominal files for GTEx eGenes
eas_nominal_dir <- file.path(getwd(), "output/GTEx_discovery/GTOP_nominal")

## EAS/GTOP all_pairs header
eas_header_file <- required_env("GTOP_HEADER_FILE")


## GTEx lead variants were used to calculate LD in 1KG EAS
ld_file <- "./output/GTEx_leadvariant_ld_1000G_EAS/all_chr.signed_r.ld.tsv.gz"

## 1KG EAS reference BIM
ref_bim_file <- paste0(required_env("EAS_REF_PREFIX"), ".bim")

## GTOP pvar / vcf-like file
gtopvcf <- vroom::vroom(
  required_env("GTOP_PVAR_FILE"),
  comment = "##",
  show_col_types = FALSE
)

out_dir <- "./fig_GTExLead_in_GTOP"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

min_proxy_r2 <- 0.8

## -----------------------------
## Helper functions
## -----------------------------

parse_chr_pos_ref_alt <- function(x) {
  tmp <- stringr::str_split_fixed(x, "_", 4)
  
  data.frame(
    variant_id = x,
    var_chr = gsub("^chr", "", tmp[, 1]),
    var_pos = suppressWarnings(as.numeric(tmp[, 2])),
    REF = tmp[, 3],
    ALT = tmp[, 4],
    stringsAsFactors = FALSE
  )
}

get_allele_sign <- function(effect_allele, A1, A2) {
  dplyr::case_when(
    is.na(effect_allele) | is.na(A1) | is.na(A2) ~ NA_real_,
    effect_allele == A1 ~  1,
    effect_allele == A2 ~ -1,
    TRUE ~ NA_real_
  )
}

make_ld_proxy_long <- function(lddt) {
  
  make_one_direction <- function(df, lead_chr, lead_bp, lead_a1, lead_a2,
                                 proxy_chr, proxy_bp, proxy_a1, proxy_a2) {
    
    dplyr::bind_rows(
      df %>%
        dplyr::transmute(
          lead_variant  = paste0("chr", .data[[lead_chr]], "_", .data[[lead_bp]], "_", .data[[lead_a2]], "_", .data[[lead_a1]]),
          proxy_variant = paste0("chr", .data[[proxy_chr]], "_", .data[[proxy_bp]], "_", .data[[proxy_a2]], "_", .data[[proxy_a1]]),
          LD_r = as.numeric(LD_r),
          LD_r2 = as.numeric(LD_r2),
          lead_A1_1KG = .data[[lead_a1]],
          lead_A2_1KG = .data[[lead_a2]],
          proxy_A1_1KG = .data[[proxy_a1]],
          proxy_A2_1KG = .data[[proxy_a2]]
        ),
      
      df %>%
        dplyr::transmute(
          lead_variant  = paste0("chr", .data[[lead_chr]], "_", .data[[lead_bp]], "_", .data[[lead_a2]], "_", .data[[lead_a1]]),
          proxy_variant = paste0("chr", .data[[proxy_chr]], "_", .data[[proxy_bp]], "_", .data[[proxy_a1]], "_", .data[[proxy_a2]]),
          LD_r = as.numeric(LD_r),
          LD_r2 = as.numeric(LD_r2),
          lead_A1_1KG = .data[[lead_a1]],
          lead_A2_1KG = .data[[lead_a2]],
          proxy_A1_1KG = .data[[proxy_a1]],
          proxy_A2_1KG = .data[[proxy_a2]]
        ),
      
      df %>%
        dplyr::transmute(
          lead_variant  = paste0("chr", .data[[lead_chr]], "_", .data[[lead_bp]], "_", .data[[lead_a1]], "_", .data[[lead_a2]]),
          proxy_variant = paste0("chr", .data[[proxy_chr]], "_", .data[[proxy_bp]], "_", .data[[proxy_a2]], "_", .data[[proxy_a1]]),
          LD_r = as.numeric(LD_r),
          LD_r2 = as.numeric(LD_r2),
          lead_A1_1KG = .data[[lead_a1]],
          lead_A2_1KG = .data[[lead_a2]],
          proxy_A1_1KG = .data[[proxy_a1]],
          proxy_A2_1KG = .data[[proxy_a2]]
        ),
      
      df %>%
        dplyr::transmute(
          lead_variant  = paste0("chr", .data[[lead_chr]], "_", .data[[lead_bp]], "_", .data[[lead_a1]], "_", .data[[lead_a2]]),
          proxy_variant = paste0("chr", .data[[proxy_chr]], "_", .data[[proxy_bp]], "_", .data[[proxy_a1]], "_", .data[[proxy_a2]]),
          LD_r = as.numeric(LD_r),
          LD_r2 = as.numeric(LD_r2),
          lead_A1_1KG = .data[[lead_a1]],
          lead_A2_1KG = .data[[lead_a2]],
          proxy_A1_1KG = .data[[proxy_a1]],
          proxy_A2_1KG = .data[[proxy_a2]]
        )
    )
  }
  
  dplyr::bind_rows(
    ## SNP_A as lead, SNP_B as proxy
    make_one_direction(
      lddt,
      lead_chr = "CHR_A",
      lead_bp  = "BP_A",
      lead_a1  = "A1_A",
      lead_a2  = "A2_A",
      proxy_chr = "CHR_B",
      proxy_bp  = "BP_B",
      proxy_a1  = "A1_B",
      proxy_a2  = "A2_B"
    ),
    
    ## SNP_B as lead, SNP_A as proxy
    make_one_direction(
      lddt,
      lead_chr = "CHR_B",
      lead_bp  = "BP_B",
      lead_a1  = "A1_B",
      lead_a2  = "A2_B",
      proxy_chr = "CHR_A",
      proxy_bp  = "BP_A",
      proxy_a1  = "A1_A",
      proxy_a2  = "A2_A"
    )
  ) %>%
    dplyr::filter(
      !is.na(lead_variant),
      !is.na(proxy_variant),
      !is.na(lead_A1_1KG),
      !is.na(lead_A2_1KG),
      !is.na(proxy_A1_1KG),
      !is.na(proxy_A2_1KG)
    ) %>%
    dplyr::distinct(lead_variant, proxy_variant, .keep_all = TRUE)
}

## -----------------------------
## Add LD proxy GTOP slope
## -----------------------------

add_eas_ld_proxy <- function(plotdf, eas2, ld, ref_bim, min_r2 = 0.8) {
  
  plotdt <- as.data.table(plotdf)
  easdt  <- as.data.table(eas2)
  lddt   <- as.data.table(ld)
  refdt  <- as.data.table(ref_bim)
  
  ## -----------------------------
  ## 0. Make sure LD table has 1KG allele information
  ## -----------------------------
  ## IMPORTANT:
  ## If LD table does not contain A1_A/A2_A/A1_B/A2_B,
  ## join them from BIM.
  ## BIM columns:
  ##   snp_id, A1, A2
  ## Here we assume:
  ##   A1 is the counted allele used by signed LD_r
  ##   A2 is the other allele
  ## -----------------------------
  
  if (!all(c("A1_A", "A2_A", "A1_B", "A2_B") %in% colnames(lddt))) {
    lddt <- lddt %>%
      dplyr::left_join(
        refdt %>%
          dplyr::select(
            SNP_A = snp_id,
            A1_A = A1,
            A2_A = A2
          ),
        by = "SNP_A"
      ) %>%
      dplyr::left_join(
        refdt %>%
          dplyr::select(
            SNP_B = snp_id,
            A1_B = A1,
            A2_B = A2
          ),
        by = "SNP_B"
      ) %>%
      as.data.table()
  }
  
  ## If CHR_A/BP_A/CHR_B/BP_B are not in LD table,
  ## try to parse them from SNP_A/SNP_B.
  ## This is only a fallback for chrpos-style SNP IDs such as 1_12345.
  if (!all(c("CHR_A", "BP_A", "CHR_B", "BP_B") %in% colnames(lddt))) {
    
    if (!all(c("SNP_A", "SNP_B") %in% colnames(lddt))) {
      stop("LD table must contain either CHR_A/BP_A/CHR_B/BP_B or SNP_A/SNP_B.")
    }
    
    snpA_mat <- stringr::str_split_fixed(gsub("^chr", "", lddt$SNP_A), "_", 2)
    snpB_mat <- stringr::str_split_fixed(gsub("^chr", "", lddt$SNP_B), "_", 2)
    
    lddt[, CHR_A := snpA_mat[, 1]]
    lddt[, BP_A  := snpA_mat[, 2]]
    lddt[, CHR_B := snpB_mat[, 1]]
    lddt[, BP_B  := snpB_mat[, 2]]
  }
  
  ## -----------------------------
  ## 1. Determine whether gene / exact pair exists in GTOP
  ## -----------------------------
  
  eas_genes <- unique(easdt$phenotype_id)
  plotdt[, gene_in_eas := phenotype_id %in% eas_genes]
  
  eas_pairs <- unique(easdt[, .(phenotype_id, variant_id)])
  eas_pairs[, pair_in_eas := TRUE]
  
  plotdt <- merge(
    plotdt,
    eas_pairs,
    by = c("phenotype_id", "variant_id"),
    all.x = TRUE
  )
  
  plotdt[is.na(pair_in_eas), pair_in_eas := FALSE]
  
  plotdt[, missing_reason := fifelse(
    !is.na(slopeeas),
    "direct_match",
    fifelse(
      !gene_in_eas,
      "gene_not_in_gtop",
      fifelse(
        gene_in_eas & !pair_in_eas,
        "variant_not_in_gtop_need_proxy",
        "other_missing"
      )
    )
  )]
  
  print(table(plotdt$missing_reason))
  
  ## -----------------------------
  ## 2. Parse GTEx lead variant alleles
  ##    Assumption: GTEx lead slope effect allele = ALT
  ## -----------------------------
  
  lead_allele_df <- parse_chr_pos_ref_alt(unique(plotdt$variant_id)) %>%
    dplyr::rename(
      lead_variant = variant_id,
      lead_chr = var_chr,
      lead_pos = var_pos,
      lead_REF = REF,
      lead_ALT = ALT
    )
  
  ## -----------------------------
  ## 3. Parse EAS proxy variant alleles
  ##    Assumption: EAS slope effect allele = ALT
  ## -----------------------------
  
  eas_proxy_allele_df <- parse_chr_pos_ref_alt(unique(easdt$variant_id)) %>%
    dplyr::rename(
      proxy_variant = variant_id,
      proxy_chr = var_chr,
      proxy_pos = var_pos,
      proxy_REF = REF,
      proxy_ALT = ALT
    )
  
  ## -----------------------------
  ## 4. Convert LD table to lead_variant -> proxy_variant
  ##
  ## IMPORTANT MODIFICATION:
  ## Do NOT directly use SNP_A/SNP_B as variant_id.
  ## Construct chr_pos_REF_ALT style IDs from:
  ##   CHR_A, BP_A, A2_A, A1_A
  ##   CHR_B, BP_B, A2_B, A1_B
  ##
  ## Also keep reversed REF/ALT names:
  ##   chr_pos_A2_A1
  ##   chr_pos_A1_A2
  ##
  ## And keep both LD directions:
  ##   SNP_A as lead, SNP_B as proxy
  ##   SNP_B as lead, SNP_A as proxy
  ## -----------------------------
  
  ld_proxy_long <- make_ld_proxy_long(lddt)
  
  ## -----------------------------
  ## 5. Only rows where gene is in EAS but GTEx lead variant is absent need proxy
  ## -----------------------------
  
  need_proxy <- plotdt %>%
    dplyr::filter(missing_reason == "variant_not_in_gtop_need_proxy") %>%
    dplyr::select(
      phenotype_id,
      lead_variant = variant_id
    ) %>%
    dplyr::distinct()
  
  ## -----------------------------
  ## 6. Find proxy and harmonize effect direction
  ## -----------------------------
  
  proxy_candidates <- need_proxy %>%
    dplyr::left_join(ld_proxy_long, by = "lead_variant") %>%
    dplyr::filter(!is.na(proxy_variant), LD_r2 >= min_r2) %>%
    dplyr::left_join(lead_allele_df, by = "lead_variant") %>%
    dplyr::left_join(eas_proxy_allele_df, by = "proxy_variant") %>%
    dplyr::mutate(
      lead_allele_sign = get_allele_sign(
        effect_allele = lead_ALT,
        A1 = lead_A1_1KG,
        A2 = lead_A2_1KG
      ),
      proxy_allele_sign = get_allele_sign(
        effect_allele = proxy_ALT,
        A1 = proxy_A1_1KG,
        A2 = proxy_A2_1KG
      ),
      LD_sign = sign(LD_r),
      final_sign = lead_allele_sign * LD_sign * proxy_allele_sign
    ) %>%
    dplyr::filter(!is.na(final_sign)) %>%
    dplyr::left_join(
      easdt %>%
        dplyr::rename(
          proxy_variant = variant_id,
          pval_nominalgtop_proxy = pval_nominal,
          slopegtop_proxy_raw = slope,
          slope_segtop_proxy = slope_se
        ),
      by = c("phenotype_id", "proxy_variant")
    ) %>%
    dplyr::filter(!is.na(slopeeas_proxy_raw))
  
  ## -----------------------------
  ## 7. Choose the best proxy
  ## -----------------------------
  
  if (nrow(proxy_candidates) > 0) {
    best_proxy <- proxy_candidates %>%
      dplyr::group_by(phenotype_id, lead_variant) %>%
      dplyr::arrange(dplyr::desc(LD_r2), dplyr::desc(abs(LD_r))) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        proxy_flip_raw_by_LD = LD_r < 0,
        proxy_flip_final = final_sign < 0,
        slopegtop_proxy_aligned = slopeeas_proxy_raw * final_sign
      )
  } else {
    best_proxy <- tibble::tibble(
      phenotype_id = character(),
      lead_variant = character(),
      proxy_variant = character(),
      LD_r = numeric(),
      LD_r2 = numeric(),
      lead_chr = character(),
      lead_pos = numeric(),
      lead_REF = character(),
      lead_ALT = character(),
      proxy_chr = character(),
      proxy_pos = numeric(),
      proxy_REF = character(),
      proxy_ALT = character(),
      lead_A1_1KG = character(),
      lead_A2_1KG = character(),
      proxy_A1_1KG = character(),
      proxy_A2_1KG = character(),
      lead_allele_sign = numeric(),
      LD_sign = numeric(),
      proxy_allele_sign = numeric(),
      final_sign = numeric(),
      proxy_flip_raw_by_LD = logical(),
      proxy_flip_final = logical(),
      pval_nominalgtop_proxy = numeric(),
      slopegtop_proxy_raw = numeric(),
      slope_segtop_proxy = numeric(),
      slopegtop_proxy_aligned = numeric()
    )
  }
  
  ## -----------------------------
  ## 8. Merge proxy result back to original plot table
  ## -----------------------------
  
  out <- plotdt %>%
    dplyr::left_join(
      best_proxy %>%
        dplyr::select(
          phenotype_id,
          variant_id = lead_variant,
          proxy_variant,
          LD_r,
          LD_r2,
          lead_chr,
          lead_pos,
          lead_REF,
          lead_ALT,
          proxy_chr,
          proxy_pos,
          proxy_REF,
          proxy_ALT,
          lead_A1_1KG,
          lead_A2_1KG,
          proxy_A1_1KG,
          proxy_A2_1KG,
          lead_allele_sign,
          LD_sign,
          proxy_allele_sign,
          final_sign,
          proxy_flip_raw_by_LD,
          proxy_flip_final,
          pval_nominalgtop_proxy,
          slopegtop_proxy_raw,
          slope_segtop_proxy,
          slopegtop_proxy_aligned
        ),
      by = c("phenotype_id", "variant_id")
    ) %>%
    dplyr::mutate(
      gtop_match_type = dplyr::case_when(
        !is.na(slopegtop) ~ "direct",
        missing_reason == "gene_not_in_gtop" ~ "gene_not_in_gtop",
        is.na(slopegtop) & !is.na(slopegtop_proxy_aligned) ~ "ld_proxy",
        missing_reason == "variant_not_in_gtop_need_proxy" & is.na(slopeeas_proxy_aligned) ~ "no_proxy_found",
        TRUE ~ "other_missing"
      ),
      
      pval_nominalgtop_final = dplyr::coalesce(pval_nominalgtop, pval_nominalgtop_proxy),
      slopegtop_final = dplyr::coalesce(slopegtop, slopegtop_proxy_aligned),
      slope_segtop_final = dplyr::coalesce(slope_segtop, slope_segtop_proxy)
    )
  
  table(out$gtop_match_type)
  return(out)
}

## -----------------------------
## Load tissue mapping
## -----------------------------

tissue_list <- fread(tissue_info_file)

gtextissue <- c(
  "Adipose_Visceral_Omentum",
  "Adrenal_Gland",
  "Liver",
  "Muscle_Skeletal",
  "Pancreas",
  "Skin_Not_Sun_Exposed_Suprapubic",
  "Spleen",
  "Whole_Blood"
)

tissue_list <- tissue_list %>%
  dplyr::filter(GTExtissueID %in% gtextissue)

## -----------------------------
## Load LD result
## -----------------------------

ld <- vroom::vroom(ld_file, show_col_types = FALSE)

## -----------------------------
## Load 1KG EAS reference BIM allele information
## -----------------------------

ref <- data.table::fread(ref_bim_file, header = FALSE)

colnames(ref) <- c("bim_chr", "snp_id", "cm", "bim_pos", "A1", "A2")

ref <- ref %>%
  dplyr::mutate(
    bim_chr = gsub("^chr", "", as.character(bim_chr)),
    A1 = as.character(A1),
    A2 = as.character(A2)
  )

## -----------------------------
## Load GTOP all_pairs header
## -----------------------------

eas_header <- vroom::vroom(
  eas_header_file,
  n_max = 1,
  col_names = TRUE,
  show_col_types = FALSE
)

## -----------------------------
## Locate GTEx eGene files
## -----------------------------

gtex_egene_files <- list.files(
  gtex_egene_dir,
  pattern = "*.egenes.txt.gz",
  full.names = TRUE
)

## -----------------------------
## Main loop
## -----------------------------

summary_list <- list()

for (i in seq_len(nrow(tissue_list))) {
  
  eas_tissue <- tissue_list$ourtissueID[i]
  gtex_tissue <- tissue_list$GTExtissueID[i]
  
  message("Processing GTEx lead in GTOP: ", gtex_tissue, " -> ", eas_tissue)
  
  ## -----------------------------
  ## GTEx eGene lead file
  ## -----------------------------
  
  gtex_egene_file <- gtex_egene_files[
    stringr::str_detect(
      basename(gtex_egene_files),
      paste0("^", stringr::fixed(gtex_tissue), "\\.")
    )
  ]
  
  if (length(gtex_egene_file) == 0) {
    warning("GTEx eGene file not found for: ", gtex_tissue)
    next
  }
  
  if (length(gtex_egene_file) > 1) {
    warning("Multiple GTEx eGene files found for ", gtex_tissue, "; using first one.")
    gtex_egene_file <- gtex_egene_file[1]
  }
  
  ## -----------------------------
  ## EAS nominal file for GTEx eGenes
  ## -----------------------------
  
  eas_nominal_file <- sprintf( "%s/%s.%s.txt.gz", eas_nominal_dir, eas_tissue, gtex_tissue)
  
  ## -----------------------------
  ## Read GTEx significant eGenes / lead variants
  ## -----------------------------
  
  gtex_lead <- vroom::vroom( gtex_egene_file, show_col_types = FALSE) %>%
    dplyr::filter(qval < 0.05) %>%
    dplyr::mutate(
      phenotype_id = stringr::str_match(gene_id, "(ENSG\\d+)\\.\\d+")[, 1],
      phenotype_id = stringr::str_remove(phenotype_id, "\\..*$"),
      variant_id = stringr::str_remove(variant_id, "_b38")
    ) %>%
    dplyr::select(
      phenotype_id, variant_id, pval_nominal,
      slope, slope_se, qval
    ) %>%
    dplyr::filter(!is.na(phenotype_id), !is.na(variant_id))
  
  ## -----------------------------
  ## Read EAS nominal result for GTEx eGenes
  ## If this file already has header, change col_names = TRUE and remove setNames().
  ## -----------------------------
  message(eas_header)
  eas <- vroom::vroom(
    eas_nominal_file,
    col_names = FALSE,
    show_col_types = FALSE
  ) %>%
    setNames(colnames(eas_header)) %>%
    dplyr::mutate(
      phenotype_id = stringr::str_remove(phenotype_id, "\\..*$"),
      variant_id = stringr::str_remove(variant_id, "_b38")
    ) %>%
    dplyr::left_join(gtopvcf, by = c("variant_id" = "ID"))
  
  eas2 <- eas %>%
    dplyr::mutate(
      variant_id = paste(`#CHROM`, POS, REF, ALT, sep = "_")
    ) %>%
    dplyr::select(
      phenotype_id,
      variant_id,
      pval_nominal,
      slope,
      slope_se
    ) %>%
    dplyr::filter(!is.na(phenotype_id), !is.na(variant_id))
  
  ## -----------------------------
  ## Direct match by phenotype_id + GTEx lead variant_id
  ## -----------------------------
  
  plotdf <- dplyr::left_join( gtex_lead, eas2, by = c("phenotype_id", "variant_id"), suffix = c("gtex", "gtop"))
  
  ## -----------------------------
  ## Add LD proxy where direct EAS variant is missing
  ## -----------------------------
  
  plotdf2 <- add_eas_ld_proxy(
    plotdf = plotdf, eas2 = eas2,
    ld = ld, ref_bim = ref, min_r2 = min_proxy_r2
  )
  
  message("GTOP match type summary: ", gtex_tissue, " -> ", eas_tissue)
  print(table(plotdf2$eas_match_type))
  
  ## -----------------------------
  ## Save table
  ## -----------------------------
  
  out_table <- sprintf(
    "%s/%s.%s.GTExLead.in_GTOP.slope.with_proxy.allele_harmonized.txt", out_dir, eas_tissue, gtex_tissue
  )
  
  vroom::vroom_write(plotdf2, out_table)
  
  ## -----------------------------
  ## Summary
  ## -----------------------------
  
  summary_df <- plotdf2 %>%
    dplyr::count(eas_match_type, name = "n") %>%
    dplyr::mutate(
      gtop_tissue = eas_tissue, gtex_tissue = gtex_tissue,
      total = sum(n), prop = n / total
    ) %>%
    dplyr::relocate(eas_tissue, gtex_tissue)
  
  summary_list[[paste(eas_tissue, gtex_tissue, sep = ".")]] <- summary_df
  
}

## -----------------------------
## Save combined summary
## -----------------------------

all_summary <- dplyr::bind_rows(summary_list)

vroom::vroom_write(
  all_summary,
  sprintf("%s/all_tissues.GTExLead_in_GTOP.match_type.summary.txt", out_dir)
)

message("Matching and allele harmonization done.")
