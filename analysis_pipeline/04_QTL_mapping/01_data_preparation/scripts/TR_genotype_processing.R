
library(data.table)
library(stringr)

## 0. Set parameters and paths
CUR_DIR <- "/path/to/word_dir"
PREFIX <- "GTOP_TR_LRS.PhaseI_160INDS"
OUT_DIR <- file.path(CUR_DIR, "output/PhaseI_160INDS/QTL/isolated")
VCF_IN <- file.path(CUR_DIR, "output/PhaseI_160INDS", paste0(PREFIX, ".0.samples.vcf.gz"))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
setwd(file.path(CUR_DIR, "output/PhaseI_160INDS/QTL"))

THREADS <- 32
MISS_RATE <- 0.85
MIN_MAF <- 0.05
MIN_MAC <- 2

## 1. Filter TRs by call rate >= 85%
system(sprintf(
  "vcftools --gzvcf %s --max-missing %.2f --recode --recode-INFO-all --out %s",
  shQuote(VCF_IN), MISS_RATE,
  shQuote(file.path(OUT_DIR, paste0(PREFIX, ".Miss85")))
))

## 2. Calculate allele frequency and filter rare/near-monomorphic TRs
system(sprintf(
  "bcftools +fill-tags %s -Oz -o %s --threads %d -- -t AF",
  shQuote(file.path(OUT_DIR, paste0(PREFIX, ".Miss85.recode.vcf"))),
  shQuote(file.path(OUT_DIR, paste0(PREFIX, ".Miss85.AF.vcf.gz"))),
  THREADS
))

## Retain TRs with MAF >= 0.05 and minor allele count >= 2
cmd <- sprintf(
  "vcftools --gzvcf %s --maf %.2f --mac %d --min-alleles 2 --recode --recode-INFO-all --stdout | bgzip -c > %s",
  shQuote(file.path(OUT_DIR, paste0(PREFIX, ".Miss85.AF.vcf.gz"))),
  MIN_MAF, MIN_MAC,
  shQuote(file.path(OUT_DIR, paste0(PREFIX, ".Miss85.AF95.AC1.vcf.gz")))
)
system(cmd)

## 3. Retain the motif copy number field (FORMAT/MC)
system(sprintf(
  "bcftools annotate -x ^FORMAT/MC %s -Oz -o %s --threads %d",
  shQuote(file.path(OUT_DIR, paste0(PREFIX, ".Miss85.AF95.AC1.vcf.gz"))),
  shQuote(file.path(OUT_DIR, paste0(PREFIX, ".Miss85.AF95.AC1.MC.vcf.gz"))),
  THREADS
))

## 4. Calculate mean motif copy number dosage
MC_VCF <- file.path(OUT_DIR,paste0(PREFIX,".Miss85.AF95.AC1.MC.vcf.gz"))
DOSAGE_VCF <- file.path(OUT_DIR,paste0(PREFIX,".Miss85.AF95.AC1.dosage.vcf"))
DOSAGE_TXT <- file.path(OUT_DIR,paste0(PREFIX,".Miss85.AF95.AC1.dosage.txt"))

stopifnot(system(sprintf("python3 %s %s %s",
  shQuote(file.path(CUR_DIR,"bin","calculate_dosage_v2.py")),
  shQuote(MC_VCF),shQuote(DOSAGE_VCF)))==0)

## 5. Extract dosage matrix
samples <- system2("bcftools",c("query","-l",shQuote(DOSAGE_VCF)),stdout=TRUE)
stopifnot(identical(samples,system2("bcftools",c("query","-l",shQuote(VCF_IN)),stdout=TRUE)))

writeLines(paste(c("CHROM","TRID","MOTIFS",samples),collapse="\t"),DOSAGE_TXT)

fmt <- "%CHROM\\t%ID\\t%INFO/MOTIFS[\\t%MC_AVG]\\n"
stopifnot(system(sprintf("bcftools query -f %s %s >> %s",
  shQuote(fmt),shQuote(DOSAGE_VCF),shQuote(DOSAGE_TXT)))==0)

geno <- fread(DOSAGE_TXT,sep="\t",header=TRUE,na.strings=".",check.names=FALSE,
              colClasses=list(character=1:3,numeric=seq_along(samples)+3L))

## Check dosage and sample order
stopifnot(identical(names(geno),c("CHROM","TRID","MOTIFS",samples)))
stopifnot(!anyNA(geno$TRID),!anyDuplicated(geno$TRID))
stopifnot(all(vapply(geno[,..samples],is.numeric,logical(1))))


## 6. Standardize TR identifiers
geno[, TRID := gsub("-", "_", TRID)]
geno[, TRID := sub("^(?!chr)", "chr", TRID, perl = TRUE)]

## Optional: inspect motifs in complex TR identifiers
## This step is only used to identify homopolymer motifs
complex_tr <- geno[grepl(",", TRID)]

if (nrow(complex_tr) > 0) {
  complex_ids <- unlist(strsplit(complex_tr$TRID, ",", fixed = TRUE))
  complex_motifs <- sub("^.*_", "", complex_ids)
  complex_motifs <- unique(complex_motifs)
  homopolymer_motifs <- complex_motifs[nchar(complex_motifs) == 1]
  print(homopolymer_motifs)
}

## 7. Simplify complex TR identifiers using the first candidate
## Keep this step consistent with the original TR identifier processing
geno[, TRID := sub(",.*", "", TRID)]

## 8. Reconstruct standardized TR identifiers using chromosome information
geno[, CHROM := as.character(CHROM)]
geno[, CHROM := ifelse(grepl("^chr", CHROM), CHROM, paste0("chr", CHROM))]
geno[, TRID := paste0(CHROM, "_", sub("^[^_]+_", "", TRID))]

## 9. Remove homopolymer TRs (motif length = 1)
geno[, MOTIF := sub("^.*_", "", TRID)]
geno <- geno[nchar(MOTIF) > 1]
geno[, MOTIF := NULL]

## 10. Sort TRs by chromosome and genomic position
chrom_levels <- c(paste0("chr", 1:22), "chrX", "chrY", "chrM")
geno[, chrom := factor(sub("_.*", "", TRID), levels = chrom_levels)]
geno[, pos := as.integer(tstrsplit(TRID, "_", fixed = TRUE)[[2]])]
geno <- setorder(geno, chrom, pos)
geno[, c("CHROM", "chrom", "pos") := NULL]

## 11. Define genotype sample columns
sample_cols <- setdiff(names(geno), c("TRID", "MOTIFS"))

## 12. Filter TRs by call rate >= 85% and remove mitochondrial TRs
mat <- as.matrix(geno[, ..sample_cols])
storage.mode(mat) <- "numeric"

call_rate <- rowMeans(!is.na(mat))
filter_geno <- geno[call_rate >= MISS_RATE & !grepl("^chrM_", TRID)]

cat("After call rate filtering:", nrow(filter_geno), "\n")

## 13. Filter TRs by genotype diversity index H >= 0.1
mat <- as.matrix(filter_geno[, ..sample_cols])
storage.mode(mat) <- "numeric"

H <- apply(mat, 1, function(x) {
  freq <- prop.table(table(x[!is.na(x)]))
  1 - sum(freq^2)
})

filter_heter <- filter_geno[H >= 0.1]

cat("After genotype diversity filtering:", nrow(filter_heter), "\n")

## 14. Remove TRs with zero genotype variance
mat <- as.matrix(filter_heter[, ..sample_cols])
storage.mode(mat) <- "numeric"

row_vars <- apply(mat, 1, var, na.rm = TRUE)
filter_sd <- filter_heter[!is.na(row_vars) & row_vars > 0]

cat("After variance filtering:", nrow(filter_sd), "\n")

## 15. Require at least two dosage categories
## For exactly two categories, each category must contain >= 3 samples
mat <- as.matrix(filter_sd[, ..sample_cols])
storage.mode(mat) <- "numeric"

keep <- apply(mat, 1, function(x) {
  tab <- table(x[!is.na(x)])
  length(tab) > 2 || (length(tab) == 2 && min(tab) >= 3)
})

filter_final <- filter_sd[keep]

cat("After genotype count filtering:", nrow(filter_final), "\n")

## 16. Replace missing dosages with zero
mat <- as.matrix(filter_final[, ..sample_cols])
storage.mode(mat) <- "numeric"
mat[is.na(mat)] <- 0

## 17. Rank-scale each TR dosage to the range [0, 2]
rank_norm_scale <- function(x) {
  r <- rank(x, ties.method = "average")
  round((r - min(r)) / (max(r) - min(r)) * 2, 4)
}

mat_norm <- t(apply(mat, 1, rank_norm_scale))

dat_out <- data.table(variant_id = filter_final$TRID)
dat_out <- cbind(dat_out, as.data.table(mat_norm))
setnames(dat_out, c("variant_id", sample_cols))

cat("Final matrix:", dim(dat_out), "\n")

fwrite(
  dat_out,
  file.path(OUT_DIR,"GTOP_TR_LRS.PhaseI_160INDS.Miss85.AF95.AC1.dosage.nohomo.simpleTR.miss15.heterZy01.SD.AC_3.zscore.txt"),
  sep = "\t")
