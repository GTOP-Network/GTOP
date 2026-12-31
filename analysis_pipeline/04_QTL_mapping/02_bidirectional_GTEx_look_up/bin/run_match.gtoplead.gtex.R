Sys.setenv(VROOM_CONNECTION_SIZE = 1024 * 1024 * 1024)

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(vroom)
})

# ==========================
# Compare GTOP lead eQTL with GTEx nominal results
# If GTOP lead variant is missing in GTEx,
# use 1KG LD proxy and harmonize effect direction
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

gtop_perm_dir <- required_env("GTOP_PERM_DIR")

gtex_header_file <- required_env("GTEX_HEADER_FILE")

gtex_nominal_dir <- file.path(getwd(), "output/GTOP_discovery/GTEx_nominal")

gtop_vcf_file <- required_env("GTOP_VCF_FILE")

ld_file <- "./output/GTOP_leadvariant_output_ld_1000G_EUR/all_chr.signed_r.ld.tsv.gz"

out_dir <- "./fig_GTOPLead_in_GTEx"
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

get_direct_allele_sign <- function(ref1, alt1, ref2, alt2) {
  dplyr::case_when(
    ref1 == ref2 & alt1 == alt2 ~  1,
    ref1 == alt2 & alt1 == ref2 ~ -1,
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
## Add LD proxy GTEx slope
## -----------------------------

add_gtex_ld_proxy <- function(plotdf, gtex2, ld, min_r2 = 0.8) {
  
  plotdt <- as.data.table(plotdf)
  gtexdt <- as.data.table(gtex2)
  lddt <- as.data.table(ld)
  
  ## LD already contains A1/A2 columns.
  
  ## -----------------------------
  ## 1. Determine whether gene / exact pair exists in GTEx
  ## -----------------------------
  
  gtex_genes <- unique(gtexdt$phenotype_id)
  plotdt[, gene_in_gtex := phenotype_id %in% gtex_genes]
  
  ## parse GTOP lead variant
  plot_allele <- parse_chr_pos_ref_alt(plotdt$variant_id) %>%
    dplyr::rename(
      variant_id = variant_id,
      lead_chr = var_chr,
      lead_pos = var_pos,
      lead_REF = REF,
      lead_ALT = ALT
    )
  
  plotdt2 <- plotdt %>%
    dplyr::left_join(plot_allele, by = "variant_id")
  
  ## parse GTEx nominal variants
  gtex_allele <- parse_chr_pos_ref_alt(gtexdt$variant_id) %>%
    dplyr::rename(
      variant_id_gtex_direct = variant_id,
      gtex_chr = var_chr,
      gtex_pos = var_pos,
      gtex_REF = REF,
      gtex_ALT = ALT
    )
  
  gtex_direct_table <- gtexdt %>%
    dplyr::rename(
      variant_id_gtex_direct = variant_id,
      pval_nominalgtex_direct = pval_nominal,
      slopegtex_direct_raw = slope,
      slope_segtex_direct = slope_se
    ) %>%
    dplyr::left_join(gtex_allele, by = "variant_id_gtex_direct")
  
  ## match by phenotype_id + chr + pos, then determine direct allele sign
  direct_match <- plotdt2 %>%
    dplyr::select(
      phenotype_id,
      variant_id,
      lead_chr,
      lead_pos,
      lead_REF,
      lead_ALT
    ) %>%
    dplyr::left_join(
      gtex_direct_table,
      by = c(
        "phenotype_id",
        "lead_chr" = "gtex_chr",
        "lead_pos" = "gtex_pos"
      )
    ) %>%
    dplyr::mutate(
      direct_allele_sign = get_direct_allele_sign(
        ref1 = lead_REF,
        alt1 = lead_ALT,
        ref2 = gtex_REF,
        alt2 = gtex_ALT
      )
    ) %>%
    dplyr::filter(!is.na(direct_allele_sign)) %>%
    dplyr::group_by(phenotype_id, variant_id) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      pval_nominalgtex_direct = pval_nominalgtex_direct,
      slopegtex_direct_aligned = slopegtex_direct_raw * direct_allele_sign
    ) %>%
    dplyr::select(
      phenotype_id,
      variant_id,
      variant_id_gtex_direct,
      direct_allele_sign,
      pval_nominalgtex_direct,
      slopegtex_direct_raw,
      slopegtex_direct_aligned,
      slope_segtex_direct,
      gtex_REF,
      gtex_ALT
    )
  
  plotdt <- plotdt2 %>%
    dplyr::left_join(
      direct_match,
      by = c("phenotype_id", "variant_id")
    ) %>%
    dplyr::mutate(
      pair_in_gtex = !is.na(slopegtex_direct_aligned),
      
      direct_match_type = dplyr::case_when(
        !is.na(slopegtex) ~ "exact_variant_id",
        is.na(slopegtex) & !is.na(slopegtex_direct_aligned) & direct_allele_sign == 1 ~ "same_allele_by_pos",
        is.na(slopegtex) & !is.na(slopegtex_direct_aligned) & direct_allele_sign == -1 ~ "reversed_allele_by_pos",
        TRUE ~ NA_character_
      ),
      

      pval_nominalgtex = dplyr::coalesce(pval_nominalgtex, pval_nominalgtex_direct),
      slopegtex = dplyr::coalesce(slopegtex, slopegtex_direct_aligned),
      slope_segtex = dplyr::coalesce(slope_segtex, slope_segtex_direct),

      
      missing_reason = dplyr::case_when(
        !is.na(slopegtex) ~ "direct_match",
        !gene_in_gtex ~ "gene_not_in_gtex",
        gene_in_gtex & is.na(slopegtex) ~ "variant_not_in_gtex_need_proxy",
        TRUE ~ "other_missing"
      )
    ) %>%
    as.data.table() %>% unique()
  
  # table(plotdt$direct_match_type)
  ## -----------------------------
  ## 2. Parse GTOP lead variant alleles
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
  ## 3. Parse GTEx proxy variant alleles
  ## -----------------------------
  
  gtex_proxy_allele_df <- parse_chr_pos_ref_alt(unique(gtexdt$variant_id)) %>%
    dplyr::rename(
      proxy_variant = variant_id,
      proxy_chr = var_chr,
      proxy_pos = var_pos,
      proxy_REF = REF,
      proxy_ALT = ALT
    )
  
  ## -----------------------------
  ## 4. Convert LD table to lead_variant -> proxy_variant
  ##    Keep both directions and swap A1/A2 accordingly
  ## -----------------------------
  
  ld_proxy_long <- make_ld_proxy_long(lddt)
  
  ## -----------------------------
  ## 5. Only rows where gene is in GTEx but lead variant is absent need proxy
  ## -----------------------------
  
  need_proxy <- plotdt %>%
    dplyr::filter(missing_reason == "variant_not_in_gtex_need_proxy") %>%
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
    dplyr::left_join(gtex_proxy_allele_df, by = "proxy_variant") %>%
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
      gtexdt %>%
        dplyr::rename(
          proxy_variant = variant_id,
          pval_nominalgtex_proxy = pval_nominal,
          slopegtex_proxy_raw = slope,
          slope_segtex_proxy = slope_se
        ),
      by = c("phenotype_id", "proxy_variant")
    ) %>%
    dplyr::filter(!is.na(slopegtex_proxy_raw))
  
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
        slopegtex_proxy_aligned = slopegtex_proxy_raw * final_sign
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
      pval_nominalgtex_proxy = numeric(),
      slopegtex_proxy_raw = numeric(),
      slope_segtex_proxy = numeric(),
      slopegtex_proxy_aligned = numeric()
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
          pval_nominalgtex_proxy,
          slopegtex_proxy_raw,
          slope_segtex_proxy,
          slopegtex_proxy_aligned
        ),
      by = c("phenotype_id", "variant_id")
    ) %>%
    dplyr::mutate(
      gtex_match_type = dplyr::case_when(
        !is.na(slopegtex) ~ "direct",
        missing_reason == "gene_not_in_gtex" ~ "gene_not_in_gtex",
        is.na(slopegtex) & !is.na(slopegtex_proxy_aligned) ~ "ld_proxy",
        missing_reason == "variant_not_in_gtex_need_proxy" & is.na(slopegtex_proxy_aligned) ~ "no_proxy_found",
        TRUE ~ "other_missing"
      ),
      
      pval_nominalgtex_final = dplyr::coalesce(pval_nominalgtex, pval_nominalgtex_proxy),
      slopegtex_final = dplyr::coalesce(slopegtex, slopegtex_proxy_aligned),
      slope_segtex_final = dplyr::coalesce(slope_segtex, slope_segtex_proxy)
    )
  
  return(out)
  # length(unique(out$phenotype_id))
}

## -----------------------------
## Load tissue mapping
## -----------------------------

tissue_list <- fread(tissue_info_file)

## -----------------------------
## Load LD result
## -----------------------------

ld <- vroom::vroom(ld_file, show_col_types = FALSE)

## ref_bim loading removed; LD file already contains A1/A2 information.

## -----------------------------
## Load GTOP variant information
## This is used to convert GTOP variant_id to chr_pos_REF_ALT
## -----------------------------

ourvariant <- vroom::vroom(
  gtop_vcf_file,
  comment = "##",
  col_select = c(1, 2, 3, 4, 5),
  show_col_types = FALSE
) %>%
  tidyr::unite("newid", `#CHROM`, POS, REF, ALT, sep = "_", remove = FALSE)

## -----------------------------
## Load GTEx header
## grep-extracted GTEx nominal file has no header,
## so we borrow column names from allpairs file
## -----------------------------

gtexheader <- vroom::vroom(
  gtex_header_file, n_max = 1, col_names = TRUE, show_col_types = FALSE
)

## -----------------------------
## Main loop
## -----------------------------

summary_list <- list()

plotdf_list <- list()

for (i in seq_len(nrow(tissue_list))) {
  
  tissue <- tissue_list$ourtissueID[i]
  gtissue <- tissue_list$GTExtissueID[i]
  
  message("Processing: ", tissue, " vs ", gtissue)
  
  gtop_perm_file <- sprintf(
    "%s/%s.perm.cis_qtl.txt.gz", gtop_perm_dir, tissue
  )
  
  gtex_nominal_file <- sprintf(
    "%s/%s.%s.txt.gz", gtex_nominal_dir, tissue, gtissue
  )
  
  ## -----------------------------
  ## Read GTOP lead eQTL
  ## -----------------------------
  
  our <- vroom::vroom(
    gtop_perm_file, show_col_types = FALSE
  ) %>% dplyr::filter(qval < 0.05)
  
  ## -----------------------------
  ## Read GTEx nominal for all GTOP eGenes
  ## -----------------------------
  
  gtex <- vroom::vroom(
    gtex_nominal_file, col_names = FALSE, show_col_types = FALSE
  ) %>% 
    setNames(colnames(gtexheader))
  
  ## -----------------------------
  ## Format GTOP table
  ## GTOP variant_id is mapped to chr_pos_REF_ALT through VCF
  ## -----------------------------
  
  our <- our %>%
    dplyr::left_join(
      ourvariant,
      by = c("variant_id" = "ID")
    ) %>%
    dplyr::mutate(
      phenotype_id = dplyr::if_else(
        stringr::str_detect(phenotype_id, "^ENSG"),
        stringr::str_match(phenotype_id, "(ENSG\\d+)\\.\\d+")[, 2],
        phenotype_id
      )
    )
  
  our2 <- our %>%
    dplyr::select(
      phenotype_id,
      variant_id = newid,
      pval_nominal,
      slope,
      slope_se,
      rsid = variant_id
    ) %>%
    dplyr::filter(!is.na(variant_id))
  
  ## -----------------------------
  ## Format GTEx nominal table
  ## GTEx variant_id is converted from chr_pos_REF_ALT_b38 to chr_pos_REF_ALT
  ## -----------------------------
  
  gtex2 <- gtex %>%
    dplyr::mutate(
      phenotype_id = stringr::str_match(gene_id, "(ENSG\\d+)\\.\\d+")[, 2],
      variant_id = stringr::str_remove(variant_id, "_b38")
    ) %>%
    dplyr::select(
      phenotype_id, variant_id,
      pval_nominal, slope, slope_se
    ) %>%
    dplyr::filter(!is.na(phenotype_id), !is.na(variant_id))
  
  ## -----------------------------
  ## Direct match by phenotype_id + variant_id
  ## -----------------------------
  
  plotdf <- dplyr::left_join(
    our2,
    gtex2,
    by = c("phenotype_id", "variant_id"),
    suffix = c("gtop", "gtex")
  )
  
  plotdf %>% dplyr::filter(!is.na(slopegtex))
  ## -----------------------------
  ## Add LD proxy where direct GTEx variant is missing
  ## -----------------------------
  
  plotdf2 <- add_gtex_ld_proxy(
    plotdf = plotdf,
    gtex2 = gtex2,
    ld = ld,
    min_r2 = min_proxy_r2
  )
  
  message("GTEx match type summary: ", tissue, " vs ", gtissue)
  print(table(plotdf2$gtex_match_type))
  
  ## -----------------------------
  ## Save table with proxy and allele harmonization information
  ## -----------------------------
  
  out_table <- sprintf(
    "%s/%s.%s.leadqtl.slope.plot.with_proxy.allele_harmonized.txt",
    out_dir, tissue, gtissue
  )
  
  vroom::vroom_write(plotdf2, out_table)
  
  ## -----------------------------
  ## Save summary
  ## -----------------------------
  plotdf2 %>% group_by(gtex_match_type) %>% 
    dplyr::summarise(num=n_distinct(variant_id))
  
  summary_df <- plotdf2 %>%
    dplyr::count(gtex_match_type, name = "n") %>%
    dplyr::mutate(
      tissue = tissue,
      gtissue = gtissue,
      total = sum(n),
      prop = n / total
    ) %>%
    dplyr::relocate(tissue, gtissue)
  
  summary_list[[paste(tissue, gtissue, sep = ".")]] <- summary_df
  
plotdf_list <- rbind(plotdf_list, 
      plotdf2 %>%
      dplyr::filter(!is.na(slopegtop), !is.na(slopegtex_final)))

}

## -----------------------------
## Save combined summary
## -----------------------------

all_summary <- dplyr::bind_rows(summary_list)

vroom::vroom_write(
  plotdf_list,
  sprintf("%s/all_tissues.GTOPLead_in_GTOP.slope_plot_list.with_proxy.allele_harmonized.txt", out_dir)
)

readr::write_tsv(plotdf_list, 
sprintf("%s/all_tissues.gtex_match_type.summary.txt", out_dir))

message("Matching and allele harmonization done.")
