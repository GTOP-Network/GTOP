library(data.table)
library(dplyr)
library(stringi)
library(stringr)
library(pbapply)
library(ggpubr)
library(purrr)
library(forcats)
library(parallel)

# Accept virtual paths when called by the Bash pipeline.
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  key <- paste0("--", name)
  index <- which(args == key)
  if (length(index) == 0) return(default)
  if (index[length(index)] == length(args)) return(default)
  args[index[length(index)] + 1]
}

ROOT_DIR <- get_arg("root", "/virtual/project/fine-mapping")
SNP_PVAR <- get_arg("snp-pvar", file.path(ROOT_DIR, "input/plink_tmp/snp.pvar"))
COVERAGE_FILE <- get_arg("coverage", file.path(ROOT_DIR, "output/GTOP_Phase1_160INDs.eGenes.Percent_995base_LRS_coverage.txt"))
FINE_MAP_RES <- get_arg("fine-map-res", file.path(ROOT_DIR, "input/Fine_mapping_res"))
GENE_INFO <- get_arg("gene-info", "/virtual/data/GTOP_gencode_v47.gene_info.txt")
OUT_DIR <- get_arg("out-dir", file.path(ROOT_DIR, "output"))
PLINK_TMP_DIR <- get_arg("plink-tmp", file.path(ROOT_DIR, "input/plink_tmp"))
RDS_DIR <- get_arg("rds-dir", file.path(PLINK_TMP_DIR, "chr_rds"))

setwd(ROOT_DIR)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

snp_pos <- fread(SNP_PVAR, skip = "#")
merged <- fread(COVERAGE_FILE, sep = "\t")
poor_coverage_gene <- merged[merged$Region_coverage <= 0.995 | merged$Gene_coverage <= 0.995,]

# Function: define CS regions within high-LD variant blocks.

rds_dir <- RDS_DIR

calc_ld_chr <- function(lead, chr = NULL, window = 1e6, cutoff ) {
  if (is.null(chr)) {
    chr_info <- causal_var %>% filter(variant_id == lead) %>% pull(chr)
    if (length(chr_info) == 0) return(NULL)
    chr <- chr_info
  }

  rds_file <- file.path(rds_dir, paste0("chr_", chr, ".rds"))
  if (!file.exists(rds_file)) {
    warning("RDS file not found for chromosome ", chr)
    return(NULL)
  }

  data <- readRDS(rds_file)
  anno <- data$anno
  anno$pos <- as.integer(anno$pos)
  geno <- data$geno

  lead_info <- anno %>% filter(variant == lead)
  if (nrow(lead_info) == 0) {
    cat("  Lead", lead, "not found in annotation\n")
    return(NULL)
  }

  region <- anno %>% filter(chr == lead_info$chr, abs(pos - lead_info$pos) <= window)
  if (nrow(region) == 0) {
    cat("  No variants in window for", lead, "\n")
    return(NULL)
  }

  mat <- geno[, region$variant, drop = FALSE]
  lead_vec <- geno[, lead]
  r <- cor(mat, lead_vec, use = "pairwise.complete.obs")[, 1]
  r2 <- r^2
  keep <- names(r2)[r2 >= cutoff]

  if (length(keep) == 0) return(NULL)

  data.frame(
    lead_variant = lead,
    lead_chr = lead_info$chr,
    lead_pos = lead_info$pos,
    ld_variant = keep,
    ld_variant_chr = anno$chr[match(keep, anno$variant)],
    ld_variant_pos = anno$pos[match(keep, anno$variant)],
    ld = r2[keep]
  )
}

# single small variant fine-mapping eQTL results -------------------------------
fine_map_res <- FINE_MAP_RES
fine_map <- fread(file.path(fine_map_res, "GTOP.finemap_ALL_tissues.snv_eQTL.txt")) %>%
  mutate(VarType = case_when(
      grepl("(INS|DEL|INV|DUP)", variant_id) ~ "SV",
      grepl("^[0-9]+$", sapply(strsplit(variant_id, "_"), function(x) x[3])) ~ "TR",
      TRUE ~ "SNV" ) )
fine_map_poor <- fine_map[fine_map$locus_id %in% poor_coverage_gene$gene_id,]
causal <- fine_map_poor %>% group_by(locus_id, cs, Tissue) %>%
  slice_max(pip, n = 1, with_ties = FALSE) %>%
  ungroup()

causal_var <- causal %>% 
  dplyr::select(c(locus_id,variant_id,VarType,cs)) %>% distinct() %>%
  dplyr::left_join(.,fread(GENE_INFO, header = FALSE),
                   by=c("locus_id"="V5"))%>%
  dplyr::select(-c(V2,V3,V4,V6,V7)) %>% setnames(c("locus_id","variant_id","VarType","cs","chr"))
causal_by_chr <- causal_var %>%distinct(locus_id,variant_id, .keep_all = TRUE) %>%split(.$chr)

dir.create("./output/SNV_Fine_mapping",showWarnings = F)
log_file <- file.path("./output/SNV_Fine_mapping/", "eqtl_ld_progress.log")
writeLines("LD calculation started", log_file)

cores <- min(24, detectCores() - 1)

ld_results <- mclapply(names(causal_by_chr), function(chr) {
  cat(sprintf("\n========== Processing chromosome %s ==========\n", chr), 
      file = log_file, append = TRUE)
  
  leads <- causal_by_chr[[chr]]$variant_id
  n_leads <- length(leads)
  
  res <- lapply(seq_along(leads), function(i) {
    lead <- leads[i]
    cat(sprintf("  [%s] %d/%d: %s\n", chr, i, n_leads, lead),
        file = log_file, append = TRUE)
    
    tryCatch(calc_ld_chr(lead, chr = chr,cutoff = median(fine_map$cs_purity)), error = function(e) {
      warning(sprintf("Error processing %s: %s", lead, e$message))
      NULL
    })
  })
  
  bind_rows(res)
}, mc.cores = cores, mc.preschedule = TRUE)

ld_table <- bind_rows(ld_results)
ld_table_region <- dplyr::left_join(causal_var,ld_table %>% dplyr::select(-ld_variant_chr),
                                    by=c("variant_id"="lead_variant", "chr"="lead_chr"))%>% 
  group_by(locus_id,variant_id,cs) %>%
  mutate(start=min(ld_variant_pos,lead_pos),end=max(ld_variant_pos,lead_pos))
fwrite(ld_table_region,"./output/SNV_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.causal_variant_within_medianPurity.block.txt",sep = "\t")

chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")

ld_block_bed <- ld_table_region %>% ungroup() %>%
  mutate(locus_id=paste0(locus_id,"@",variant_id)) %>%
  dplyr::select(chr, start, end, locus_id) %>%
  distinct() %>%
  dplyr::filter(!is.na(start)) %>%
  mutate(chr = factor(chr, levels = chr_order)) %>%
  arrange(chr, start, end) %>%
  mutate(chr = as.character(chr))

fwrite(ld_block_bed,"./output/SNV_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.causal_variant_within_medianPurity.block.sorted.bed",sep = "\t",col.names = F)


# define fine_map CS block 


region_tmp <- dplyr::left_join(fine_map_poor,snp_pos %>% dplyr::select(`#CHROM`,POS,ID)%>%
                             mutate(`#CHROM`=paste0("chr",`#CHROM`)),by=c("variant_id"="ID"))%>%
  mutate(start=ifelse(VarType=="SNV",POS,word(variant_id,start=2,end=2,sep=fixed("_"))),
         end=ifelse(VarType=="SNV",POS,ifelse(VarType=="TR",word(variant_id,start=3,end=3,sep=fixed("_")),
                                       ifelse(grepl("INS",variant_id),as.integer(word(variant_id,start=2,end=2,sep=fixed("_")))+1,
                                              as.integer(word(variant_id,start=2,end=2,sep=fixed("_")))+
                                                           as.integer(word(variant_id,start=-1L,end=-1L,sep=fixed("_")))))),
         chr=ifelse(VarType=="SNV",`#CHROM`,word(variant_id,start=1,end=1,sep=fixed("_"))))

region <- region_tmp %>%
  group_by(locus_id,cs,Tissue)%>%
  mutate(start = ifelse(n_distinct(variant_id) > 1 & n_distinct(start) > 1,min(as.integer(start), na.rm = TRUE),
      as.integer(start) - 250000),
    end = ifelse( n_distinct(variant_id) > 1 & n_distinct(end) > 1,max(as.integer(end), na.rm = TRUE),
      as.integer(end) + 250000 ),
    start_cs = min(as.integer(start), na.rm = TRUE),
    start_cs= ifelse(as.integer(start_cs) < 0,1,as.integer(start_cs)),
    end_cs = max(as.integer(end), na.rm = TRUE) ) %>%
  ungroup()

fwrite(region,"./output/SNV_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.CS.block.txt",sep = "\t")

chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
region_unique <- region %>% dplyr::select(c(chr,start_cs,end_cs,locus_id))%>%
  mutate(locus_id=paste0(locus_id,"@",start_cs,"@",end_cs))%>%
  distinct()%>%
  mutate(chr = factor(chr, levels = chr_order)) %>%
  arrange(chr, start_cs, end_cs) %>%
  mutate(chr = as.character(chr))
fwrite(region_unique,"./output/SNV_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.CS.block.sorted.bed",sep = "\t",col.names = F)



# single SV fine-mapping eQTL results -------------------------------
fine_map <- fread(file.path(FINE_MAP_RES, "GTOP.finemap_ALL_tissues.sv_eQTL.txt"))%>%
  mutate(VarType = case_when(
    grepl("(INS|DEL|INV|DUP)", variant_id) ~ "SV",
    grepl("^[0-9]+$", sapply(strsplit(variant_id, "_"), function(x) x[3])) ~ "TR",
    TRUE ~ "SNV" ) )
fine_map_poor <- fine_map[fine_map$locus_id %in% poor_coverage_gene$gene_id,]
length(unique(fine_map_poor$locus_id))/length(unique(fine_map$locus_id))

causal <- fine_map_poor %>% group_by(locus_id, cs, Tissue) %>%
  slice_max(pip, n = 1, with_ties = FALSE) %>%
  ungroup()

causal_var <- causal %>% 
  dplyr::select(c(locus_id,variant_id,VarType,cs)) %>% distinct() %>%
  dplyr::left_join(.,fread(GENE_INFO, header = FALSE),
                   by=c("locus_id"="V5"))%>%
  dplyr::select(-c(V2,V3,V4,V6,V7)) %>% setnames(c("locus_id","variant_id","VarType","cs","chr"))
causal_by_chr <- causal_var %>%distinct(locus_id,variant_id, .keep_all = TRUE) %>%split(.$chr)

log_file <- file.path("./output/SV_Fine_mapping/", "eqtl_ld_progress.log")
writeLines("LD calculation started", log_file)

cores <- min(24, detectCores() - 1)

ld_results <- mclapply(names(causal_by_chr), function(chr) {
  cat(sprintf("\n========== Processing chromosome %s ==========\n", chr), 
      file = log_file, append = TRUE)
  
  leads <- causal_by_chr[[chr]]$variant_id
  n_leads <- length(leads)
  
  res <- lapply(seq_along(leads), function(i) {
    lead <- leads[i]
    cat(sprintf("  [%s] %d/%d: %s\n", chr, i, n_leads, lead),
        file = log_file, append = TRUE)
    
    tryCatch(calc_ld_chr(lead, chr = chr,cutoff = median(fine_map$cs_purity)), error = function(e) {
      warning(sprintf("Error processing %s: %s", lead, e$message))
      NULL
    })
  })
  
  bind_rows(res)
}, mc.cores = cores, mc.preschedule = TRUE)

ld_table <- bind_rows(ld_results)
ld_table_region <- dplyr::left_join(causal_var,ld_table %>% dplyr::select(-ld_variant_chr),
                                    by=c("variant_id"="lead_variant", "chr"="lead_chr"))%>% 
  group_by(locus_id,variant_id,cs) %>%
  mutate(start=min(ld_variant_pos,lead_pos),end=max(ld_variant_pos,lead_pos))
fwrite(ld_table_region,"./output/SV_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.causal_variant_within_medianPurity.block.txt",sep = "\t")

chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")

ld_block_bed <- ld_table_region %>% ungroup() %>%
  mutate(locus_id=paste0(locus_id,"@",variant_id)) %>%
  dplyr::select(chr, start, end, locus_id) %>%
  distinct() %>%
  dplyr::filter(!is.na(start)) %>%
  mutate(chr = factor(chr, levels = chr_order)) %>%
  arrange(chr, start, end) %>%
  mutate(chr = as.character(chr))

fwrite(ld_block_bed,"./output/SV_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.causal_variant_within_medianPurity.block.sorted.bed",sep = "\t",col.names = F)

# define fine_map CS block 
region_tmp <- dplyr::left_join(fine_map_poor,snp_pos %>% dplyr::select(`#CHROM`,POS,ID)%>%
                                 mutate(`#CHROM`=paste0("chr",`#CHROM`)),by=c("variant_id"="ID"))%>%
  mutate(start=ifelse(VarType=="SNV",POS,word(variant_id,start=2,end=2,sep=fixed("_"))),
         end=ifelse(VarType=="SNV",POS,ifelse(VarType=="TR",word(variant_id,start=3,end=3,sep=fixed("_")),
                                              ifelse(grepl("INS",variant_id),as.integer(word(variant_id,start=2,end=2,sep=fixed("_")))+1,
                                                     as.integer(word(variant_id,start=2,end=2,sep=fixed("_")))+
                                                       as.integer(word(variant_id,start=-1L,end=-1L,sep=fixed("_")))))),
         chr=ifelse(VarType=="SNV",`#CHROM`,word(variant_id,start=1,end=1,sep=fixed("_"))))

region <- region_tmp %>%
  group_by(locus_id,cs,Tissue)%>%
  mutate(start = ifelse(n_distinct(variant_id) > 1 & n_distinct(start) > 1,min(as.integer(start), na.rm = TRUE),
                        as.integer(start) - 250000),
         end = ifelse( n_distinct(variant_id) > 1 & n_distinct(end) > 1,max(as.integer(end), na.rm = TRUE),
                       as.integer(end) + 250000 ),
         start_cs = min(as.integer(start), na.rm = TRUE),
         start_cs= ifelse(as.integer(start_cs) < 0,1,as.integer(start_cs)),
         end_cs = max(as.integer(end), na.rm = TRUE) ) %>%
  ungroup()

fwrite(region,"./output/SV_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.CS.block.txt",sep = "\t")

chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
region_unique <- region %>% dplyr::select(c(chr,start_cs,end_cs,locus_id))%>%
  mutate(locus_id=paste0(locus_id,"@",start_cs,"@",end_cs))%>%
  distinct()%>%
  mutate(chr = factor(chr, levels = chr_order)) %>%
  arrange(chr, start_cs, end_cs) %>%
  mutate(chr = as.character(chr))
fwrite(region_unique,"./output/SV_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.CS.block.sorted.bed",sep = "\t",col.names = F)

# single TR fine-mapping eQTL results -------------------------------
fine_map <- fread(file.path(FINE_MAP_RES, "GTOP.finemap_ALL_tissues.tr_eQTL.txt"))%>%
  mutate(VarType = case_when(
    grepl("(INS|DEL|INV|DUP)", variant_id) ~ "SV",
    grepl("^[0-9]+$", sapply(strsplit(variant_id, "_"), function(x) x[3])) ~ "TR",
    TRUE ~ "SNV" ) )
fine_map_poor <- fine_map[fine_map$locus_id %in% poor_coverage_gene$gene_id,]
length(unique(fine_map_poor$locus_id))/length(unique(fine_map$locus_id))

causal <- fine_map_poor %>% group_by(locus_id, cs, Tissue) %>%
  slice_max(pip, n = 1, with_ties = FALSE) %>%
  ungroup()

causal_var <- causal %>%
  dplyr::select(c(locus_id,variant_id,VarType,cs)) %>% distinct() %>%
  dplyr::left_join(.,fread(GENE_INFO, header = FALSE),
                   by=c("locus_id"="V5"))%>%
  dplyr::select(-c(V2,V3,V4,V6,V7)) %>% setnames(c("locus_id","variant_id","VarType","cs","chr"))
causal_by_chr <- causal_var %>%distinct(locus_id,variant_id, .keep_all = TRUE) %>%split(.$chr)

log_file <- file.path("./output/TR_Fine_mapping/", "eqtl_ld_progress.log")
writeLines("LD calculation started", log_file)

cores <- min(24, detectCores() - 1)

ld_results <- mclapply(names(causal_by_chr), function(chr) {
  cat(sprintf("\n========== Processing chromosome %s ==========\n", chr), 
      file = log_file, append = TRUE)
  
  leads <- causal_by_chr[[chr]]$variant_id
  n_leads <- length(leads)
  
  res <- lapply(seq_along(leads), function(i) {
    lead <- leads[i]
    cat(sprintf("  [%s] %d/%d: %s\n", chr, i, n_leads, lead),
        file = log_file, append = TRUE)
    
    tryCatch(calc_ld_chr(lead, chr = chr,cutoff = median(fine_map$cs_purity)), error = function(e) {
      warning(sprintf("Error processing %s: %s", lead, e$message))
      NULL
    })
  })
  
  bind_rows(res)
}, mc.cores = cores, mc.preschedule = TRUE)

ld_table <- bind_rows(ld_results)
ld_table_region <- dplyr::left_join(causal_var,ld_table %>% dplyr::select(-ld_variant_chr),
                                    by=c("variant_id"="lead_variant", "chr"="lead_chr"))%>% 
  group_by(locus_id,variant_id,cs) %>%
  mutate(start=min(ld_variant_pos,lead_pos),end=max(ld_variant_pos,lead_pos))
fwrite(ld_table_region,"./output/TR_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.causal_variant_within_medianPurity.block.txt",sep = "\t")

chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")

ld_block_bed <- ld_table_region %>% ungroup() %>%
  mutate(locus_id=paste0(locus_id,"@",variant_id)) %>%
  dplyr::select(chr, start, end, locus_id) %>%
  distinct() %>%
  dplyr::filter(!is.na(start)) %>%
  mutate(chr = factor(chr, levels = chr_order)) %>%
  arrange(chr, start, end) %>%
  mutate(chr = as.character(chr))

fwrite(ld_block_bed,"./output/TR_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.causal_variant_within_medianPurity.block.sorted.bed",sep = "\t",col.names = F)

# define fine_map CS block 
region_tmp <- dplyr::left_join(fine_map_poor,snp_pos %>% dplyr::select(`#CHROM`,POS,ID)%>%
                                 mutate(`#CHROM`=paste0("chr",`#CHROM`)),by=c("variant_id"="ID"))%>%
  mutate(start=ifelse(VarType=="SNV",POS,word(variant_id,start=2,end=2,sep=fixed("_"))),
         end=ifelse(VarType=="SNV",POS,ifelse(VarType=="TR",word(variant_id,start=3,end=3,sep=fixed("_")),
                                              ifelse(grepl("INS",variant_id),as.integer(word(variant_id,start=2,end=2,sep=fixed("_")))+1,
                                                     as.integer(word(variant_id,start=2,end=2,sep=fixed("_")))+
                                                       as.integer(word(variant_id,start=-1L,end=-1L,sep=fixed("_")))))),
         chr=ifelse(VarType=="SNV",`#CHROM`,word(variant_id,start=1,end=1,sep=fixed("_"))))

region <- region_tmp %>%
  group_by(locus_id,cs,Tissue)%>%
  mutate(start = ifelse(n_distinct(variant_id) > 1 & n_distinct(start) > 1,min(as.integer(start), na.rm = TRUE),
                        as.integer(start) - 250000),
         end = ifelse( n_distinct(variant_id) > 1 & n_distinct(end) > 1,max(as.integer(end), na.rm = TRUE),
                       as.integer(end) + 250000 ),
         start_cs = min(as.integer(start), na.rm = TRUE),
         start_cs= ifelse(as.integer(start_cs) < 0,1,as.integer(start_cs)),
         end_cs = max(as.integer(end), na.rm = TRUE) ) %>%
  ungroup()

fwrite(region,"./output/TR_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.CS.block.txt",sep = "\t")

chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
region_unique <- region %>% dplyr::select(c(chr,start_cs,end_cs,locus_id))%>%
  mutate(locus_id=paste0(locus_id,"@",start_cs,"@",end_cs))%>%
  distinct()%>%
  mutate(chr = factor(chr, levels = chr_order)) %>%
  arrange(chr, start_cs, end_cs) %>%
  mutate(chr = as.character(chr))
fwrite(region_unique,"./output/TR_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.CS.block.sorted.bed",sep = "\t",col.names = F)

# Joint fine-mapping results eQTL-------------------------------

fine_map <- fread(file.path(FINE_MAP_RES, "GTOP.finemap_ALL_tissues.joint_eQTL.txt"))%>%
  mutate(VarType = case_when(
    grepl("(INS|DEL|INV|DUP)", variant_id) ~ "SV",
    grepl("^[0-9]+$", sapply(strsplit(variant_id, "_"), function(x) x[3])) ~ "TR",
    TRUE ~ "SNV" ) )
fine_map_poor <- fine_map[fine_map$locus_id %in% poor_coverage_gene$gene_id,]
length(unique(fine_map_poor$locus_id))/length(unique(fine_map$locus_id))

causal <- fine_map_poor %>% group_by(locus_id, cs, Tissue) %>%
  slice_max(pip, n = 1, with_ties = FALSE) %>%
  ungroup()

causal_var <- causal %>%
  dplyr::select(c(locus_id,variant_id,VarType,cs)) %>% distinct() %>%
  dplyr::left_join(.,fread(GENE_INFO, header = FALSE),
                   by=c("locus_id"="V5"))%>%
  dplyr::select(-c(V2,V3,V4,V6,V7)) %>% setnames(c("locus_id","variant_id","VarType","cs","chr"))
causal_by_chr <- causal_var %>%distinct(locus_id,variant_id, .keep_all = TRUE) %>%split(.$chr)

log_file <- file.path("./output/Joint_Fine_mapping/", "eqtl_ld_progress.log")
writeLines("LD calculation started", log_file)

cores <- min(24, detectCores() - 1)

ld_results <- mclapply(names(causal_by_chr), function(chr) {
  cat(sprintf("\n========== Processing chromosome %s ==========\n", chr), 
      file = log_file, append = TRUE)
  
  leads <- causal_by_chr[[chr]]$variant_id
  n_leads <- length(leads)
  
  res <- lapply(seq_along(leads), function(i) {
    lead <- leads[i]
    cat(sprintf("  [%s] %d/%d: %s\n", chr, i, n_leads, lead),
        file = log_file, append = TRUE)
    
    tryCatch(calc_ld_chr(lead, chr = chr,cutoff = median(fine_map$cs_purity)), error = function(e) {
      warning(sprintf("Error processing %s: %s", lead, e$message))
      NULL
    })
  })
  
  bind_rows(res)
}, mc.cores = cores, mc.preschedule = TRUE)

ld_table <- bind_rows(ld_results)
ld_table_region <- dplyr::left_join(causal_var,ld_table %>% dplyr::select(-ld_variant_chr),
                                    by=c("variant_id"="lead_variant", "chr"="lead_chr"))%>% 
  group_by(locus_id,variant_id,cs) %>%
  mutate(start=min(ld_variant_pos,lead_pos),end=max(ld_variant_pos,lead_pos))
fwrite(ld_table_region,"./output/Joint_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.causal_variant_within_medianPurity.block.txt",sep = "\t")

chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")

ld_block_bed <- ld_table_region %>% ungroup() %>%
  mutate(locus_id=paste0(locus_id,"@",variant_id)) %>%
  dplyr::select(chr, start, end, locus_id) %>%
  distinct() %>%
  dplyr::filter(!is.na(start)) %>%
  mutate(chr = factor(chr, levels = chr_order)) %>%
  arrange(chr, start, end) %>%
  mutate(chr = as.character(chr))

fwrite(ld_block_bed,"./output/Joint_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.causal_variant_within_medianPurity.block.sorted.bed",sep = "\t",col.names = F)


# define fine_map CS block 


region_tmp <- dplyr::left_join(fine_map_poor,snp_pos %>% dplyr::select(`#CHROM`,POS,ID)%>%
                                 mutate(`#CHROM`=paste0("chr",`#CHROM`)),by=c("variant_id"="ID"))%>%
  mutate(start=ifelse(VarType=="SNV",POS,word(variant_id,start=2,end=2,sep=fixed("_"))),
         end=ifelse(VarType=="SNV",POS,ifelse(VarType=="TR",word(variant_id,start=3,end=3,sep=fixed("_")),
                                              ifelse(grepl("INS",variant_id),as.integer(word(variant_id,start=2,end=2,sep=fixed("_")))+1,
                                                     as.integer(word(variant_id,start=2,end=2,sep=fixed("_")))+
                                                       as.integer(word(variant_id,start=-1L,end=-1L,sep=fixed("_")))))),
         chr=ifelse(VarType=="SNV",`#CHROM`,word(variant_id,start=1,end=1,sep=fixed("_"))))

region <- region_tmp %>%
  group_by(locus_id,cs,Tissue)%>%
  mutate(start = ifelse(n_distinct(variant_id) > 1 & n_distinct(start) > 1,min(as.integer(start), na.rm = TRUE),
                        as.integer(start) - 250000),
         end = ifelse( n_distinct(variant_id) > 1 & n_distinct(end) > 1,max(as.integer(end), na.rm = TRUE),
                       as.integer(end) + 250000 ),
         start_cs = min(as.integer(start), na.rm = TRUE),
         start_cs= ifelse(as.integer(start_cs) < 0,1,as.integer(start_cs)),
         end_cs = max(as.integer(end), na.rm = TRUE) ) %>%
  ungroup()

fwrite(region,"./output/Joint_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.CS.block.txt",sep = "\t")

chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
region_unique <- region %>% dplyr::select(c(chr,start_cs,end_cs,locus_id))%>%
  mutate(locus_id=paste0(locus_id,"@",start_cs,"@",end_cs))%>%
  distinct()%>%
  mutate(chr = factor(chr, levels = chr_order)) %>%
  arrange(chr, start_cs, end_cs) %>%
  mutate(chr = as.character(chr))
fwrite(region_unique,"./output/Joint_Fine_mapping/LRS_DP5_poor_coverage_fine_mapp_eGene.CS.block.sorted.bed",sep = "\t",col.names = F)










