
library(data.table)
library(dplyr)
library(stringi)
library(stringr)
library(pbapply)
library(ggpubr)
library(purrr)
library(readr)

tissue_info <- read.csv("/path/to/2024-10-21-aGTEx-main/expression/input/GMTiP_tissue_code_and_colors.csv", header = T)
tr_genotype <- fread("GTOP_TR_LRS.PhaseI_160INDS.Miss85.AF95.AC1.dosage.nohomo.simpleTR.miss15.heterZy01.SD.AC_3.txt.gz")
phenotype <- fread("GTOP_geneExp.all_samples.tpm.txt")

# process genotype  --------------------------------------

eqtl_data <- "/path/to/eqtl_data" # lead eQTL results across 11 tissues
fwrite(data.frame(unique(eqtl_data$variant_id[eqtl_data$VarType=="SNV"])),"./GTOP_LRS_SNV.eVariants.list",sep = "\t",col.names = F)
fwrite(data.frame(unique(eqtl_data$variant_id[eqtl_data$VarType=="SV"])),"./GTOP_LRS_SV.eVariants.list",sep = "\t",col.names = F)

system(paste(
  "plink2",
  "--export A",
  "--extract GTOP_LRS_SNV.eVariants.list",
  "--out GTOP_LRS_SNV.eVariants",
  "--vcf GTOP_LRS_SRS.small_variants.autosome_X.maf_05.recode.vcf.gz",
  "--vcf-half-call missing"
))

system(paste(
  "plink2",
  "--vcf GTOP_SV_LRS.PhaseI_160INDS.maf05.unphased.vcf.gz",
  "--extract GTOP_LRS_SV.eVariants.list",
  "--vcf-half-call missing",
  "--export A",
  "--out GTOP_SV_LRS.PhaseI_160INDS.maf05.unphased"
))

snv_genotype <- fread("GTOP_LRS_SNV.eVariants.raw")
sv_genotype <- fread("GTOP_SV_LRS.PhaseI_160INDS.maf05.unphased.raw")


# SNV eQTL --------------------------------------------------------------

library(data.table)
library(progress)

gene_ids <- phenotype[[1]]
sample_full_names <- colnames(phenotype)[-1]
geno_raw <- snv_genotype
sample_ids_geno <- geno_raw$IID
fixed_cols <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
geno_cols <- setdiff(names(geno_raw), fixed_cols)
geno_mat <- as.matrix(geno_raw[, ..geno_cols])
rownames(geno_mat) <- sample_ids_geno

get_variant_base <- function(colname) sub("_[^_]+$", "", colname)
variant_bases <- sapply(geno_cols, get_variant_base)
names(variant_bases) <- geno_cols
find_geno_col <- function(variant_id) {
  matches <- which(variant_bases == variant_id)
  if(length(matches) == 0) return(NA_character_)
  if(length(matches) > 1) warning("Multiple columns for variant ", variant_id)
  return(names(matches)[1])
}

stopifnot(c("phenotype_id", "variant_id", "Tissue_Code", "tissue") %in% names(eqtl_data))

tissue_codes <- unique(eqtl_data$Tissue_Code)

convert_to_genotype_id <- function(sample_id) {
  parts <- strsplit(sample_id, "-")[[1]]
  if(length(parts) >= 2) return(paste0("GTOP-", parts[2])) else return(NA_character_)
}
extract_tissue_code <- function(sample_id) {
  parts <- strsplit(sample_id, "-")[[1]]
  if(length(parts) >= 3) return(parts[3]) else return(NA_character_)
}

sample_info <- data.table(
  full_id = sample_full_names,
  geno_id = sapply(sample_full_names, convert_to_genotype_id),
  tissue_code = sapply(sample_full_names, extract_tissue_code)
)

sample_info <- sample_info[!is.na(geno_id) & geno_id %in% rownames(geno_mat), ]

sample_info <- sample_info[as.integer(tissue_code) %in% tissue_codes, ]
if(nrow(sample_info) == 0) stop("No samples with tissue_code present in eqtl_data")

expr_all <- as.matrix(phenotype[, ..sample_full_names])
rownames(expr_all) <- gene_ids
expr_all <- expr_all[, sample_info$full_id, drop = FALSE]

all_results <- list()
skipped_log <- list()          
total_qtls <- nrow(eqtl_data)
pb <- progress_bar$new(total = total_qtls, format = "  Progress [:bar] :percent :elapsed")

for(tc in tissue_codes) {
  samples_tc <- sample_info[as.integer(sample_info$tissue_code) == tc, ]
  if(nrow(samples_tc) < 5) {
    warning("tissue_code ", tc, " has only ", nrow(samples_tc), " samples, skip")
    next
  }
  
  expr_tc <- t(expr_all[, samples_tc$full_id, drop = FALSE])
  rownames(expr_tc) <- samples_tc$geno_id   
  expr_tc <- expr_tc[samples_tc$geno_id, , drop = FALSE]  
  
  geno_tc <- geno_mat[samples_tc$geno_id, , drop = FALSE]
  
  qtls_tc <- eqtl_data[eqtl_data$Tissue_Code == tc, ]
  if(nrow(qtls_tc) == 0) next
  
  tissue_name <- unique(qtls_tc$tissue)[1]
  
  for(i in 1:nrow(qtls_tc)) {
    pb$tick()
    gene <- qtls_tc$phenotype_id[i]
    variant <- qtls_tc$variant_id[i]
    
    if(!(gene %in% colnames(expr_tc))) {
      skipped_log[[length(skipped_log) + 1]] <- data.table(
        tissue_code = tc,
        gene_id = gene,
        variant_id = variant,
        comparison = "all",
        reason = paste("Gene not found:", gene)
      )
      next
    }
    
    geno_col <- find_geno_col(variant)
    if(is.na(geno_col) || !(geno_col %in% colnames(geno_tc))) {
      skipped_log[[length(skipped_log) + 1]] <- data.table(
        tissue_code = tc,
        gene_id = gene,
        variant_id = variant,
        comparison = "all",
        reason = paste("Variant not found:", variant)
      )
      next
    }
    
    expr_vec <- expr_tc[, gene]
    gt_vec <- geno_tc[, geno_col]
    names(gt_vec) <- rownames(geno_tc)
    
    keep <- !is.na(expr_vec) & !is.na(gt_vec)
    if(sum(keep) < 4) {
      skipped_log[[length(skipped_log) + 1]] <- data.table(
        tissue_code = tc,
        gene_id = gene,
        variant_id = variant,
        comparison = "all",
        reason = paste("Insufficient non-NA samples:", sum(keep))
      )
      next
    }
    expr_keep <- expr_vec[keep]
    gt_keep <- gt_vec[keep]
    
    expr_0 <- expr_keep[gt_keep == 0]
    expr_1 <- expr_keep[gt_keep == 1]
    expr_2 <- expr_keep[gt_keep == 2]
    
    n0 <- length(expr_0); n1 <- length(expr_1); n2 <- length(expr_2)
    mean0 <- if(n0>0) mean(expr_0) else NA
    mean1 <- if(n1>0) mean(expr_1) else NA
    mean2 <- if(n2>0) mean(expr_2) else NA

    comps <- list(
      list(g1="0", g2="1", expr1=expr_0, expr2=expr_1, n1=n0, n2=n1, mean1=mean0, mean2=mean1),
      list(g1="0", g2="2", expr1=expr_0, expr2=expr_2, n1=n0, n2=n2, mean1=mean0, mean2=mean2),
      list(g1="1", g2="2", expr1=expr_1, expr2=expr_2, n1=n1, n2=n2, mean1=mean1, mean2=mean2)
    )
    
    for(comp in comps) {
      g1 <- comp$g1; g2 <- comp$g2
      n1 <- comp$n1; n2 <- comp$n2
      
      if(n1 < 2 || n2 < 2) {
        skipped_log[[length(skipped_log) + 1]] <- data.table(
          tissue_code = tc,
          gene_id = gene,
          variant_id = variant,
          comparison = paste0(g1, "vs", g2),
          reason = sprintf("Insufficient samples: n(%s)=%d, n(%s)=%d", g1, n1, g2, n2)
        )
        next
      }
      
      mean1 <- comp$mean1; mean2 <- comp$mean2

      if(mean1 <= 0 || mean2 <= 0) {
        skipped_log[[length(skipped_log) + 1]] <- data.table(
          tissue_code = tc,
          gene_id = gene,
          variant_id = variant,
          comparison = paste0(g1, "vs", g2),
          reason = sprintf("Mean expression <=0: mean(%s)=%.3f, mean(%s)=%.3f", g1, mean1, g2, mean2)
        )
        next
      }
      
      log2FC <- log2(mean2 / mean1)
      
      wilcox_res <- wilcox.test(comp$expr1, comp$expr2, exact = FALSE)
      p_val <- wilcox_res$p.value
      
      all_results[[length(all_results) + 1]] <- data.table(
        tissue_code = tc,
        tissue = tissue_name,
        gene_id = gene,
        variant_id = variant,
        comparison = paste0(g1, "vs", g2),
        n_group1 = n1,
        n_group2 = n2,
        mean_expr_group1 = mean1,
        mean_expr_group2 = mean2,
        log2FC = log2FC,
        p_value = p_val
      )
    }
  }
}

if(length(all_results) > 0) {
  final_dt <- rbindlist(all_results)
  final_dt[, q_value := p.adjust(p_value, method = "fdr")]
  fwrite(final_dt, "./SNV.eQTL.all_comparisons.txt", sep = "\t")
} else {
  message("No results produced.")
}

if(length(skipped_log) > 0) {
  skipped_dt <- rbindlist(skipped_log)
  fwrite(skipped_dt, "./SNV.eQTL.skipped_reasons.txt", sep = "\t")
  message(sprintf("Total skipped comparisons: %d", nrow(skipped_dt)))
} else {
  message("No comparisons skipped.")
}


# SV eQTL -----------------------------------------------------------------

gene_ids <- phenotype[[1]]
sample_full_names <- colnames(phenotype)[-1]

geno_raw <- sv_genotype
sample_ids_geno <- geno_raw$IID
fixed_cols <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
geno_cols <- setdiff(names(geno_raw), fixed_cols)
geno_mat <- as.matrix(geno_raw[, ..geno_cols])
rownames(geno_mat) <- sample_ids_geno

get_variant_base <- function(colname) sub("_[^_]+$", "", colname)
variant_bases <- sapply(geno_cols, get_variant_base)
names(variant_bases) <- geno_cols
find_geno_col <- function(variant_id) {
  matches <- which(variant_bases == variant_id)
  if(length(matches) == 0) return(NA_character_)
  if(length(matches) > 1) warning("Multiple columns for variant ", variant_id)
  return(names(matches)[1])
}

stopifnot(c("phenotype_id", "variant_id", "Tissue_Code", "tissue") %in% names(eqtl_data))

tissue_codes <- unique(eqtl_data$Tissue_Code)

convert_to_genotype_id <- function(sample_id) {
  parts <- strsplit(sample_id, "-")[[1]]
  if(length(parts) >= 2) return(paste0("GTOP-", parts[2])) else return(NA_character_)
}
extract_tissue_code <- function(sample_id) {
  parts <- strsplit(sample_id, "-")[[1]]
  if(length(parts) >= 3) return(parts[3]) else return(NA_character_)
}

sample_info <- data.table(
  full_id = sample_full_names,
  geno_id = sapply(sample_full_names, convert_to_genotype_id),
  tissue_code = sapply(sample_full_names, extract_tissue_code)
)

sample_info <- sample_info[!is.na(geno_id) & geno_id %in% rownames(geno_mat), ]

sample_info <- sample_info[as.integer(tissue_code) %in% tissue_codes, ]
if(nrow(sample_info) == 0) stop("No samples with tissue_code present in eqtl_data")

expr_all <- as.matrix(phenotype[, ..sample_full_names])
rownames(expr_all) <- gene_ids
expr_all <- expr_all[, sample_info$full_id, drop = FALSE]

all_results <- list()
skipped_log <- list()          
total_qtls <- nrow(eqtl_data[eqtl_data$VarType=="SV",])
pb <- progress_bar$new(total = total_qtls, format = "  Progress [:bar] :percent :elapsed")

for(tc in tissue_codes) {
  samples_tc <- sample_info[as.integer(sample_info$tissue_code) == tc, ]
  if(nrow(samples_tc) < 5) {
    warning("tissue_code ", tc, " has only ", nrow(samples_tc), " samples, skip")
    next
  }
  
  expr_tc <- t(expr_all[, samples_tc$full_id, drop = FALSE])
  rownames(expr_tc) <- samples_tc$geno_id   
  expr_tc <- expr_tc[samples_tc$geno_id, , drop = FALSE]  
  
  geno_tc <- geno_mat[samples_tc$geno_id, , drop = FALSE]
  
  qtls_tc <- eqtl_data[eqtl_data$Tissue_Code == tc & eqtl_data$VarType=="SV", ]
  if(nrow(qtls_tc) == 0) next
  
  tissue_name <- unique(qtls_tc$tissue)[1]
  
  for(i in 1:nrow(qtls_tc)) {
    pb$tick()
    gene <- qtls_tc$phenotype_id[i]
    variant <- qtls_tc$variant_id[i]
    
    if(!(gene %in% colnames(expr_tc))) {
      skipped_log[[length(skipped_log) + 1]] <- data.table(
        tissue_code = tc,
        gene_id = gene,
        variant_id = variant,
        comparison = "all",
        reason = paste("Gene not found:", gene)
      )
      next
    }
    
    geno_col <- find_geno_col(variant)
    if(is.na(geno_col) || !(geno_col %in% colnames(geno_tc))) {
      skipped_log[[length(skipped_log) + 1]] <- data.table(
        tissue_code = tc,
        gene_id = gene,
        variant_id = variant,
        comparison = "all",
        reason = paste("Variant not found:", variant)
      )
      next
    }
    
    expr_vec <- expr_tc[, gene]
    gt_vec <- geno_tc[, geno_col]
    names(gt_vec) <- rownames(geno_tc)
    
    keep <- !is.na(expr_vec) & !is.na(gt_vec)
    if(sum(keep) < 4) {
      skipped_log[[length(skipped_log) + 1]] <- data.table(
        tissue_code = tc,
        gene_id = gene,
        variant_id = variant,
        comparison = "all",
        reason = paste("Insufficient non-NA samples:", sum(keep))
      )
      next
    }
    expr_keep <- expr_vec[keep]
    gt_keep <- gt_vec[keep]
    
    expr_0 <- expr_keep[gt_keep == 0]
    expr_1 <- expr_keep[gt_keep == 1]
    expr_2 <- expr_keep[gt_keep == 2]
    
    n0 <- length(expr_0); n1 <- length(expr_1); n2 <- length(expr_2)
    mean0 <- if(n0>0) mean(expr_0) else NA
    mean1 <- if(n1>0) mean(expr_1) else NA
    mean2 <- if(n2>0) mean(expr_2) else NA
    
    comps <- list(
      list(g1="0", g2="1", expr1=expr_0, expr2=expr_1, n1=n0, n2=n1, mean1=mean0, mean2=mean1),
      list(g1="0", g2="2", expr1=expr_0, expr2=expr_2, n1=n0, n2=n2, mean1=mean0, mean2=mean2),
      list(g1="1", g2="2", expr1=expr_1, expr2=expr_2, n1=n1, n2=n2, mean1=mean1, mean2=mean2)
    )
    
    for(comp in comps) {
      g1 <- comp$g1; g2 <- comp$g2
      n1 <- comp$n1; n2 <- comp$n2
      
      if(n1 < 2 || n2 < 2) {
        skipped_log[[length(skipped_log) + 1]] <- data.table(
          tissue_code = tc,
          gene_id = gene,
          variant_id = variant,
          comparison = paste0(g1, "vs", g2),
          reason = sprintf("Insufficient samples: n(%s)=%d, n(%s)=%d", g1, n1, g2, n2)
        )
        next
      }
      
      mean1 <- comp$mean1; mean2 <- comp$mean2
      
      if(mean1 <= 0 || mean2 <= 0) {
        skipped_log[[length(skipped_log) + 1]] <- data.table(
          tissue_code = tc,
          gene_id = gene,
          variant_id = variant,
          comparison = paste0(g1, "vs", g2),
          reason = sprintf("Mean expression <=0: mean(%s)=%.3f, mean(%s)=%.3f", g1, mean1, g2, mean2)
        )
        next
      }
      
      log2FC <- log2(mean2 / mean1)
      
      wilcox_res <- wilcox.test(comp$expr1, comp$expr2, exact = FALSE)
      p_val <- wilcox_res$p.value
      
      all_results[[length(all_results) + 1]] <- data.table(
        tissue_code = tc,
        tissue = tissue_name,
        gene_id = gene,
        variant_id = variant,
        comparison = paste0(g1, "vs", g2),
        n_group1 = n1,
        n_group2 = n2,
        mean_expr_group1 = mean1,
        mean_expr_group2 = mean2,
        log2FC = log2FC,
        p_value = p_val
      )
    }
  }
}

if(length(all_results) > 0) {
  final_dt <- rbindlist(all_results)
  final_dt[, q_value := p.adjust(p_value, method = "fdr")]
  fwrite(final_dt, "SV.eQTL.all_comparisons.txt", sep = "\t")
} else {
  message("No results produced.")
}


# TR eQTL -----------------------------------------------------------------
library(data.table)
library(dplyr)

expr_mat <- as.matrix(phenotype[, -1, with = FALSE])
rownames(expr_mat) <- phenotype[[1]]

geno_mat <- as.matrix(tr_genotype[, -(1:2), with = FALSE])
rownames(geno_mat) <- tr_genotype$TRID

pheno_samples <- colnames(expr_mat)
geno_samples <- colnames(geno_mat)

pheno_donor <- sub("^GTOP-([A-Z0-9]+)-.*$", "\\1", pheno_samples)
geno_donor <- sub("^GTOP-", "", geno_samples)

sample_info <- data.table(sample_id = pheno_samples,donor_id = pheno_donor,
  tissue_code = as.integer(sapply(pheno_samples, function(x) strsplit(x, "-")[[1]][3])))

sig_eqtl <- eqtl_data[eqtl_data$qval < 0.05 & eqtl_data$VarType == "TR",]

calc_log2fc <- function(expr, cn){
  
  keep <- !is.na(expr) & !is.na(cn)
  expr <- expr[keep];cn <- cn[keep]
  if(length(expr) < 10) return(NA_real_)
  uniq_cn <- sort(unique(cn))
  if(length(uniq_cn) < 2) return(NA_real_)
  n_level <- max(1, floor(length(uniq_cn) * 0.2))
  low_cn <- uniq_cn[1:n_level]
  high_cn <- uniq_cn[(length(uniq_cn) - n_level + 1):length(uniq_cn)]
  low_idx <- which(cn %in% low_cn)
  high_idx <- which(cn %in% high_cn)
  #if(length(low_idx) < 3 | length(high_idx) < 3) return(NA_real_)
  low_mean <- mean(expr[low_idx], na.rm = TRUE)
  high_mean <- mean(expr[high_idx], na.rm = TRUE)
  log2((high_mean + 0.01) / (low_mean + 0.01))
}

log2fc_vec <- rep(NA_real_, nrow(sig_eqtl))

for(i in seq_len(nrow(sig_eqtl))){
  
  if(i %% 1000 == 0){
    cat(i, "/", nrow(sig_eqtl), "\n")
  }
  
  gene_id <- sig_eqtl$phenotype_id[i]
  tr_id <- sig_eqtl$variant_id[i]
  tissue_code_i <- sig_eqtl$Tissue_Code[i]
  
  if(!(gene_id %in% rownames(expr_mat))) next
  if(!(tr_id %in% rownames(geno_mat))) next
  
  samples_tc <- sample_info[tissue_code == tissue_code_i]
  
  if(nrow(samples_tc) < 10) next
  
  expr_idx <- match(samples_tc$sample_id, colnames(expr_mat))
  geno_idx <- match(samples_tc$donor_id, geno_donor)
  
  keep <- !is.na(expr_idx) & !is.na(geno_idx)
  
  if(sum(keep) < 10) next
  
  expr <- as.numeric(expr_mat[gene_id, expr_idx[keep]])
  cn <- as.numeric(geno_mat[tr_id, geno_idx[keep]])
  
  log2fc_vec[i] <- calc_log2fc(expr, cn)
}

setDT(sig_eqtl)
sig_eqtl[, log2FC_CN20 := log2fc_vec]

filtered_eqtl <- sig_eqtl[!is.na(log2FC_CN20) & abs(log2FC_CN20) >= 0.5]
cat("Significant TR-eQTLs:", nrow(sig_eqtl), "\n")
cat("After |log2FC| >= 0.5:", nrow(filtered_eqtl), "\n")
fwrite(sig_eqtl, "TR.eQTL.log2FC_CN20.txt", sep = "\t")




