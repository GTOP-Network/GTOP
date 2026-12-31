library(data.table)
library(dplyr)
library(magrittr)


# functions
gt_dosage <- function(x){
  if(x != "./."){
    numbers <- as.numeric(strsplit(x,split = "/",fixed = T)[[1]])
    return(sum(numbers))
  }else{
    return(NA)
  }
}

get_gt <- function(df,varid){
  gt <- as.character(df[df$ID==varid,-1])
  names(gt) <- names(df)[-1]
  df_gt <- data.frame(INDS=names(gt),GT=as.numeric(sapply(gt,gt_dosage)))
  return(df_gt)
}

get_pheno <- function(df,gene){
  normTPM <- as.numeric(df[df$phenotype_id==gene,-1])
  df_pheno <- data.frame(INDS=names(df)[-1],pheno=normTPM)
  return(df_pheno)
}

combine_pheno_geno_covs <- function(df_ph,df_gt,df_covs){
  df1 <- merge(df_ph,df_gt,by="INDS")
  df2 <- merge(df1,df_covs,by="INDS")
  return(df2)
}

# load high pip SV in joint fine mapping
dat.highPIP_sv <- readRDS("./input/dat.highPIP_sv.RDS")

# filtering SVs without tagging SNVs
dat.sv <- dat.highPIP_sv %>% filter(!is.na(SNV))

# load genotype mat
df_genotype <- fread("./input/Genotype.table.txt",sep="\t",header=T)
df_condition_res <- data.frame()
for(i in 1:dim(dat.sv)[1]){
  cat(dat.sv$locus_id[i],", SV: ",dat.sv$variant_id[i], ", SNV: ",dat.sv$SNV[i],"\n")
  gene <- dat.sv$locus_id[i]
  sv <- dat.sv$variant_id[i]
  snv <- dat.sv$SNV[i]
  tissue <- dat.sv$Tissue[i]
  
  df_phe <- fread(paste0("./input/phenotype/",tissue,".phenotype.bed"),header=T,sep="\t")
  df_phe <- df_phe[,c(-1,-2,-3)]
  dat.phe <- get_pheno(df_phe,gene)
  
  
  gt.sv <- get_gt(df_genotype,sv)
  gt.snv <- get_gt(df_genotype,snv)
  names(gt.sv) <- c("INDS","GT_SV")
  names(gt.snv) <- c("INDS","GT_SNV")
  dat.gt <- merge(gt.sv,gt.snv,by="INDS")
  dat.cov <- read.table(paste0("./input/covariates/",tissue,".covariates.txt"),header=T,sep="\t",check.names = F)
  rownames(dat.cov) <- dat.cov$ID
  dat.cov$ID <- NULL
  df_mat_cov <- as.data.frame(t(dat.cov))
  df_mat_cov$INDS <- rownames(df_mat_cov)
  df_mat_cov %<>% select(all_of(c("INDS",rownames(dat.cov))))
  
  # combine regression matrix
  df_test_dat <- combine_pheno_geno_covs(dat.phe,dat.gt,df_mat_cov)
  rownames(df_test_dat) <- df_test_dat$INDS
  df_test_dat$INDS <- NULL
  
  # test model 0 / 2
  covars <- setdiff(
    colnames(df_test_dat), c("pheno", "GT_SV", "GT_SNV"))
  
  formula0 <- as.formula(
    paste("pheno ~ GT_SV +",paste(covars, collapse = " + "))
  )
  
  formula1 <- as.formula(
    paste("pheno ~ GT_SV + GT_SNV +", paste(covars, collapse = " + ") )
  )
  
  fit0 <- lm(formula0, data=df_test_dat)
  fit1 <- lm(formula1, data=df_test_dat)
  beta0 <- NA
  p0 <- NA
  beta1 <- NA
  p1 <- NA
  cor_sv_snv <- cor(df_test_dat$GT_SV,df_test_dat$GT_SNV,use="complete.obs")
  if(!is.na(coef(fit0)['GT_SV'])){
    beta0 = coef(summary(fit0))["GT_SV","Estimate"]
    p0 = coef(summary(fit0))["GT_SV","Pr(>|t|)"]
  }else{
    beta0 <- NA
    p0 <- NA
  }
  if(!is.na(coef(fit1)['GT_SV'])){
    beta1 = coef(summary(fit1))["GT_SV","Estimate"]
    p1 = coef(summary(fit1))["GT_SV","Pr(>|t|)"]
  }else{
    beta1 <- NA
    p1 <- NA
  }
  res <- data.frame(
    Beta_0 = beta0,
    Pval_0 = p0,
    Beta_1 = beta1,
    Pval_1 = p1,
    SV_SNV = cor_sv_snv
  )
  
  df_condition_res <- rbind(df_condition_res,res)
}

df_condition_res$gene_tissue <- dat.sv$gene_tissue
saveRDS(df_condition_res,file = "./df_condition_res.sv.RDS")
