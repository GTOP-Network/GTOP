Sys.setenv(VROOM_CONNECTION_SIZE = 1024 * 1024 * 1024)
#mt

suppressPackageStartupMessages({
  library(data.table)
  library(future.apply)
  library(tidyverse)
})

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
## /path/to/1000G.EAS.maf01.bed
## /path/to/1000G.EAS.maf01.bim
## /path/to/1000G.EAS.maf01.fam
ref_prefix <- required_env("EAS_REF_PREFIX")

out_dir <- "./output/GTEx_leadvariant_ld_1000G_EAS"

plink <- required_env("PLINK_EAS")

n_cores <- 12

ld_window_kb <- 1000
ld_window_r2 <- 0.6

## -----------------------------
## 创建输出目录
## -----------------------------

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "snp_lists"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plink_out"), recursive = TRUE, showWarnings = FALSE)

## -----------------------------
## 检查 PLINK reference 是否存在
## -----------------------------

bed <- paste0(ref_prefix, ".bed")
bim <- paste0(ref_prefix, ".bim")
fam <- paste0(ref_prefix, ".fam")

if (!file.exists(bed) || !file.exists(bim) || !file.exists(fam)) {
  stop("Reference PLINK files missing: ", ref_prefix)
}


files <- list.files(
  required_env("GTEX_EGENE_DIR"),
  pattern = "*.egenes.txt.gz",
  full.names = TRUE
)

gtextislist <- c(
  "Adipose_Visceral_Omentum",
  "Adrenal_Gland",
  "Liver",
  "Muscle_Skeletal",
  "Pancreas",
  "Skin_Not_Sun_Exposed_Suprapubic",
  "Spleen",
  "Whole_Blood"
)

files <- files[stringr::str_detect(files, paste0(gtextislist, collapse = "|"))]

per <- vroom::vroom(files, id = "path") %>%
  dplyr::filter(qval < 0.05) %>%
  dplyr::mutate(
    phenotype_id = stringr::str_split(gene_id, "\\.", simplify = TRUE)[, 1],
    tissue = stringr::str_split(basename(path), "\\.", simplify = TRUE)[, 1]
  ) %>%
  dplyr::select(
    chr,
    pos = variant_pos,
    rsid = rs_id_dbSNP151_GRCh38p7,
    snp_id = variant_id,
    gene = phenotype_id,
    tissue
  ) %>% 
  mutate(snp_id=str_remove_all(snp_id, "_b38|chr"))

readr::write_tsv(per, "./output/gtex.eqtl.leadvariant.txt")

## -----------------------------


snps <- per %>%
  dplyr::select(-gene, -tissue) %>%
  dplyr::filter(!is.na(snp_id), snp_id != ".") %>%
  dplyr::mutate(
    chr = stringr::str_split_fixed(snp_id, "_", 4)[, 1],
    pos = stringr::str_split_fixed(snp_id, "_", 4)[, 2],
    ref = stringr::str_split_fixed(snp_id, "_", 4)[, 3],
    alt = stringr::str_split_fixed(snp_id, "_", 4)[, 4]
  )

snps <- dplyr::bind_rows(
  snps %>%
    dplyr::mutate(snp_id = paste(chr, pos, ref, alt, sep = "_")),
  
  snps %>%
    dplyr::mutate(snp_id = paste(chr, pos, alt, ref, sep = "_"))
) %>%
  dplyr::select(-ref, -alt) %>%
  dplyr::distinct() %>%
  data.table::as.data.table()

required_cols <- c("chr", "pos", "snp_id")


snps[, chr := gsub("^chr", "", as.character(chr))]
snps <- snps[chr %in% c(as.character(1:22), "X")]
snps <- unique(snps, by = c("chr", "snp_id"))

message("Total autosomal SNPs: ", nrow(snps))

## -----------------------------

bim_dt <- fread(bim, header = FALSE)
colnames(bim_dt) <- c("bim_chr", "snp_id", "cm", "bim_pos", "A1", "A2")

bim_dt[, bim_chr := gsub("^chr", "", as.character(bim_chr))]

snps_in_bim <- snps[snp_id %in% bim_dt$snp_id]
snps_not_in_bim <- snps[!snp_id %in% bim_dt$snp_id]

message("SNPs found in BIM: ", nrow(snps_in_bim))
message("SNPs not found in BIM: ", nrow(snps_not_in_bim))

fwrite(
  snps_not_in_bim,
  file.path(out_dir, "target_snps_not_in_bim.tsv"),
  sep = "\t"
)

snps <- snps_in_bim


## -----------------------------


chr_list <- sort(unique(snps$chr))

for (cc in chr_list) {
  fwrite(
    snps[chr == cc, .(snp_id)],
    file = file.path(out_dir, "snp_lists", paste0("chr", cc, ".snplist")),
    col.names = FALSE
  )
}

## -----------------------------

run_one_chr <- function(cc) {
  
  target_list <- file.path(out_dir, "snp_lists", paste0("chr", cc, ".snplist"))
  out_prefix <- file.path(out_dir, "plink_out", paste0("chr", cc))
  
  if (!file.exists(target_list) || file.info(target_list)$size == 0) {
    warning("Empty target SNP list for chr", cc)
    return(data.table(chr = cc, status = "empty_snp_list"))
  }
  
  cmd <- sprintf(
    paste(
      "%s",
      "--bfile %s",
      "--chr %s",
      "--r gz",
      "--ld-snp-list %s",
      "--ld-window-kb %s",
      "--ld-window 999999",
      "--ld-window-r2 %s",
      "--out %s"
    ),
    shQuote(plink),
    shQuote(ref_prefix),
    cc,
    shQuote(target_list),
    ld_window_kb,
    ld_window_r2,
    shQuote(out_prefix)
  )
  
  message("Running chr", cc, ": ", cmd)
  
  exit_code <- system(cmd)
  
  if (exit_code != 0) {
    warning("PLINK failed for chr", cc)
    return(data.table(chr = cc, status = "plink_failed"))
  }
  
  ld_file <- paste0(out_prefix, ".ld.gz")
  
  if (!file.exists(ld_file)) {
    warning("No LD output for chr", cc)
    return(data.table(chr = cc, status = "no_ld_output"))
  }
  
  data.table(
    chr = cc,
    status = "done",
    ld_file = ld_file
  )
}

plan(multisession, workers = n_cores)

status <- rbindlist(
  future_lapply(chr_list, run_one_chr),
  fill = TRUE
)

fwrite(
  status,
  file.path(out_dir, "plink_status.tsv"),
  sep = "\t"
)

message("Finished PLINK jobs.")
print(status)

## -----------------------------


ld_files <- status[status == "done" & file.exists(ld_file), ld_file]



ld_all <- rbindlist(
  lapply(ld_files, function(f) {
    x <- fread(f)
    x[, source_file := basename(f)]
    x
  }),
  fill = TRUE
)


ld_all[, LD_r := as.numeric(R)]
ld_all[, LD_r2 := LD_r^2]
ld_all[, flip_proxy_beta_raw := LD_r < 0]

## -----------------------------


ld_all <- ld_all %>%
  dplyr::left_join(
    bim_dt %>%
      dplyr::select(
        SNP_A = snp_id,
        A1_A = A1,
        A2_A = A2,
        BIM_CHR_A = bim_chr,
        BIM_POS_A = bim_pos
      ),
    by = "SNP_A"
  ) %>%
  dplyr::left_join(
    bim_dt %>%
      dplyr::select(
        SNP_B = snp_id,
        A1_B = A1,
        A2_B = A2,
        BIM_CHR_B = bim_chr,
        BIM_POS_B = bim_pos
      ),
    by = "SNP_B"
  ) %>%
  as.data.table()

fwrite(
  ld_all,
  file = file.path(out_dir, "all_chr.signed_r.ld.tsv.gz"),
  sep = "\t"
)

message(
  "Merged signed LD result written to: ",
  file.path(out_dir, "all_chr.signed_r.ld.tsv.gz")
)

## -----------------------------


observed_snps <- unique(c(ld_all$SNP_A, ld_all$SNP_B))
missing_targets <- snps[!snp_id %in% observed_snps]

fwrite(
  missing_targets,
  file = file.path(out_dir, "target_snps_without_ld_output.tsv"),
  sep = "\t"
)

message("SNPs without LD output: ", nrow(missing_targets))

## -----------------------------


per2 <- per %>%
  dplyr::mutate(
    chr = gsub("^chr", "", as.character(chr))
  ) %>%
  dplyr::left_join(
    bim_dt %>%
      dplyr::select(
        snp_id,
        bim_chr,
        bim_pos,
        A1,
        A2
      ),
    by = "snp_id"
  )

readr::write_tsv(
  per2,
  file.path(out_dir, "gtex.eqtl.leadvariant.with_bim_allele.txt")
)

message("Done.")