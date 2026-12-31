

library(data.table)
library(tidyverse)

# prepare genotype --------------------------------------------------------

## 1. Define paths
outdir <- "/path/to/output/"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
snv_vcf <- "GTOP_LRS_SRS.small_variants.autosome_X.maf_05.recode.vcf.gz"
sv_vcf <- "GTOP_SV_LRS.PhaseI_160INDS.maf05.unphased.vcf.gz"

## 2. Read QTL files
qtl_sig <- "all_vartype_lead_xQTL.txt"

## 3. Generate variant lists by variant type
for(vtype in c("SNV","SV","TR")) {
  ids <- sort(unique(qtl_sig[VarType==vtype,variant_id]))
  fwrite(data.table(variant_id=ids), file.path(outdir,paste0("GTOP_LRS_",vtype,".allQTL.Variants.list")),col.names=FALSE,sep="\t")
  message(vtype,": ",length(ids)," unique significant variants")
}

## 4. Extract SNV/SV genotypes using PLINK2
run_plink <- function(vcf, variant_list, prefix, logfile) {
  if(!file.exists(vcf)) stop("VCF not found: ",vcf)
  if(!file.exists(variant_list)) stop("Variant list not found: ",variant_list)
  
  args <- c(
    "--vcf",vcf,
    "--extract",variant_list,
    "--vcf-half-call","missing",
    "--export","A", "--out",prefix)
  
  cmd <- paste(
    "module load biosoft/plink_2.3alpha &&",
    "plink2",paste(shQuote(args),collapse=" "),
    "2>&1 | tee",shQuote(logfile) )
  message("Running PLINK2: ",prefix)
  status <- system2( "/bin/bash", c("-o","pipefail","-lc",shQuote(cmd)) )
  if(status != 0) {stop("PLINK2 extraction failed: ",prefix, ". Check log: ",logfile)
  }
  
  raw_file <- paste0(prefix,".raw")
  if(!file.exists(raw_file))
    stop("PLINK2 finished but RAW file was not generated: ",raw_file)
  
  d <- fread(raw_file,nrows=0)
  message("Completed: ",prefix," | Genotype columns: ",ncol(d)-6)
  invisible(raw_file)
}

## SNV extraction
snv_list <- file.path(outdir,"GTOP_LRS_SNV.allQTL.Variants.list")
snv_out <- file.path(outdir,"GTOP_LRS_SNV.allQTL")
run_plink(
  vcf=snv_vcf,
  variant_list=snv_list,
  prefix=snv_out,
  logfile=file.path(outdir,"SNV_plink2.log")
)

## SV extraction
sv_list <- file.path(outdir,"GTOP_LRS_SV.allQTL.Variants.list")
sv_out <- file.path(outdir,"GTOP_LRS_SV.allQTL")

run_plink(
  vcf=sv_vcf,
  variant_list=sv_list,
  prefix=sv_out,
  logfile=file.path(outdir,"SV_plink2.log"))

## Final report
message("QTL variant extraction completed.")
message("SNV genotype: ",paste0(snv_out,".raw"))
message("SV genotype: ",paste0(sv_out,".raw"))

# main function -----------------------------------------------------------

library(data.table)
library(parallel)

## ============================================================
## 1. Configuration
## ============================================================

qtl_root <- "/xQTL_summary/sQTL"
ju_dir <- "/path/to/original_transcript_usage" ## Raw leafcutter2 junction ratio (before normalization) 
tu_dir <- "path/to/original_transcript_usage" ## Raw transcript usage proportions (before normalization )

geno_file <- list(
  SNV="GTOP_LRS_SNV.allQTL.raw",
  SV="GTOP_LRS_SV.allQTL.raw",
  TR="GTOP_TR_LRS.PhaseI_160INDS.Miss85.AF95.AC1.dosage.nohomo.simpleTR.miss15.heterZy01.SD.AC_3.txt.gz"
)

input_dir <- file.path(outdir,"Input")
cache_dir <- file.path(input_dir,"phenotype_cache")
log_dir <- file.path(outdir,"Log")
result_dir <- file.path(outdir,"Results")

for(d in c(outdir,input_dir,cache_dir,log_dir,result_dir))
  dir.create(d,recursive=TRUE,showWarnings=FALSE)

## Parallel and filtering parameters
N_WORKERS <- 2L
DT_THREADS <- 1L
min_qval <- 0.05
min_samples <- 10L
min_group <- 2L
tr_tail_fraction <- 0.20
data.table::setDTthreads(DT_THREADS)

## ============================================================
## 2. Logging
## ============================================================

log_msg <- function(logfile,...){
  msg <- paste0(format(Sys.time(),"%F %T"),
                " | ",paste0(...,collapse=""))
  cat(msg,"\n")
  cat(msg,"\n",file=logfile,append=TRUE)
}

## ============================================================
## 3. Read QTL files with progress
## ============================================================

read_qtl <- function(type){
  
  files <- Sys.glob(file.path(
    qtl_root,type,"*","permutation","*.cis_qtl.*"
  ))
  
  if(!length(files)) stop("No QTL files: ",type)
  
  logfile <- file.path(log_dir,paste0("read_",type,".log"))
  writeLines(character(),logfile)
  res <- vector("list",length(files))
  
  for(i in seq_along(files)){
    t0 <- Sys.time()
    f <- files[i]
    log_msg(logfile,"Reading ",i,"/",length(files),": ",basename(f))
    
    d <- fread(f,showProgress=FALSE)
    parts <- strsplit(normalizePath(f,mustWork=FALSE),"/")[[1]]
    idx <- match(type,parts)
    
    d[,`:=`(
      QTL=type,
      VarType=parts[idx+1],
      tissue=sub("\\..*$","",basename(f))
    )]
    
    res[[i]] <- d
    
    log_msg(logfile,"  Rows=",nrow(d), " | Time=",round(as.numeric(difftime( Sys.time(),t0,units="secs")),1)," sec")
  }
  
  ans <- rbindlist(res,fill=TRUE)
  log_msg(logfile,"Completed ",type," | Total QTL=",nrow(ans))
  ans
}

qtl_list <- list(juQTL=read_qtl("juQTL"), tuQTL=read_qtl("tuQTL"))

## ============================================================
## 4. Read genotype matrix
## ============================================================

read_genotype <- function(type,logfile){
  
  f <- geno_file[[type]]
  if(!file.exists(f)) stop("Genotype file not found: ",f)
  
  t0 <- Sys.time()
  log_msg(logfile,"Reading genotype: ",f)
  
  d <- fread(f,showProgress=FALSE)
  
  if(type=="TR"){
    if(!all(c("TRID","MOTIFS") %in% names(d)))
      stop("Invalid TR genotype format")
    
    #mat <- as.matrix(d[, -c("TRID","MOTIFS"),with=FALSE])
    mat <- as.matrix(d[, setdiff(names(d), c("TRID","MOTIFS")), with=FALSE])
    rownames(mat) <- d$TRID
  } else {
    fixed <- c("FID","IID","PAT","MAT","SEX","PHENOTYPE")
    if(!all(fixed %in% names(d)))
      stop("Invalid PLINK raw format: ",type)
    
    cols <- setdiff(names(d),fixed)
    mat <- as.matrix(d[,..cols])
    rownames(mat) <- d$IID
    attr(mat,"variant_base") <- setNames(
      sub("_[^_]+$","",cols),cols
    )
  }
  
  storage.mode(mat) <- "numeric"
  
  log_msg(logfile,"Genotype loaded: ",
          nrow(mat)," variants x ",ncol(mat)," samples",
          " | Time=",round(as.numeric(difftime(
            Sys.time(),t0,units="mins")),2)," min")
  
  mat
}

find_variant <- function(mat,id){
  if(id %in% colnames(mat)) return(id)
  base <- attr(mat,"variant_base")
  hit <- names(base)[base==id]
  if(!length(hit)) return(NA_character_)
  if(length(hit)>1) warning("Multiple genotype columns: ",id)
  hit[1]
}

## ============================================================
## 5. Sample ID conversion
## ============================================================

to_geno_id <- function(x){
  vapply(strsplit(x,"-",fixed=TRUE),function(z){
    if(length(z)>=2) paste0("GTOP-",z[2]) else NA_character_
  },character(1))
}

to_tr_donor <- function(x,qtype){
  if(qtype=="juQTL"){
    return(vapply(strsplit(x,"-",fixed=TRUE),function(z){
      if(length(z)>=2) z[2] else NA_character_
    },character(1)))
  }
  sub("^GTOP-","",x)
}

parse_frac <- function(x){
  vapply(as.character(x),function(z){
    if(is.na(z) || !nzchar(z) || z==".") return(NA_real_)
    p <- strsplit(z,"/",fixed=TRUE)[[1]]
    if(length(p)!=2) return(NA_real_)
    a <- suppressWarnings(as.numeric(p[1]))
    b <- suppressWarnings(as.numeric(p[2]))
    if(is.na(a) || is.na(b) || b==0) NA_real_ else a/b
  },numeric(1))
}

## ============================================================
## 6. Phenotype reading and cache
## ============================================================

get_phenotype <- function(org,qtype,logfile){
  
  cache_subdir <- file.path(cache_dir,qtype)
  dir.create(cache_subdir,recursive=TRUE,showWarnings=FALSE)
  
  cache_file <- file.path(cache_subdir,paste0(org,".rds"))
  
  source_file <- if(qtype=="juQTL"){
    file.path(ju_dir,paste0(org,"_regtools"),
              "leafcutter2.cluster_ratios.gz")
  } else {
    file.path(tu_dir,paste0(org,".tu.bed.gz"))
  }
  
  if(!file.exists(source_file)){
    log_msg(logfile,"Phenotype file missing: ",source_file)
    return(NULL)
  }
  
  fi <- file.info(source_file)
  source_meta <- list(
    size=unname(fi$size),
    mtime=as.numeric(fi$mtime)
  )
  
  ## Check cache
  if(file.exists(cache_file)){
    t0 <- Sys.time()
    log_msg(logfile,"Checking cache: ",org)
    
    obj <- tryCatch(readRDS(cache_file),error=function(e) NULL)
    
    if(!is.null(obj) &&
       identical(obj$source_meta,source_meta)){
      log_msg(logfile,"CACHE HIT: ",org,
              " | Dim=",paste(dim(obj$expr),collapse=" x "),
              " | Time=",round(as.numeric(difftime(
                Sys.time(),t0,units="secs")),1)," sec")
      return(obj$expr)
    }
    
    log_msg(logfile,"CACHE MISS: rebuilding ",org)
  }
  
  ## Read source file
  t0 <- Sys.time()
  log_msg(logfile,"Reading phenotype: ",source_file,
          " | Size=",round(fi$size/1024^2,2)," MB")
  
  ph <- fread(source_file,showProgress=FALSE)
  
  log_msg(logfile,"Phenotype loaded: ",nrow(ph)," features x ",
          ncol(ph)," columns",
          " | Time=",round(as.numeric(difftime(
            Sys.time(),t0,units="secs")),1)," sec")
  
  if(qtype=="juQTL"){
    
    feature_ids <- ph[[1]]
    samples <- names(ph)[-1]
    
    ## Convert junction usage a/b into numeric values
    t0 <- Sys.time()
    log_msg(logfile,"Starting junction usage conversion: ",
            length(samples)," samples")
    
    for(j in seq_along(samples)){
      s <- samples[j]
      data.table::set(ph,j=s,value=parse_frac(ph[[s]]))
      
      if(j==1 || j %% 25==0 || j==length(samples)){
        log_msg(logfile,"  Conversion progress: ",
                j,"/",length(samples),
                " (",round(100*j/length(samples),1),"%)")
      }
    }
    
    log_msg(logfile,"Junction conversion completed | Time=",
            round(as.numeric(difftime(
              Sys.time(),t0,units="mins")),2)," min")
    
  } else {
    
    ## TU phenotype is already numeric
    feature_ids <- ph[[4]]
    samples <- names(ph)[-(1:4)]
    log_msg(logfile,"TU phenotype: numeric matrix; no fraction conversion")
  }
  
  ## Build numeric matrix
  t0 <- Sys.time()
  log_msg(logfile,"Building phenotype matrix")
  
  expr <- as.matrix(ph[,..samples])
  rownames(expr) <- feature_ids
  storage.mode(expr) <- "numeric"
  
  log_msg(logfile,"Matrix completed: ",
          nrow(expr)," features x ",ncol(expr)," samples")
  
  ## Save cache
  t0 <- Sys.time()
  saveRDS(
    list(source_meta=source_meta,expr=expr),
    cache_file,compress=FALSE
  )
  
  log_msg(logfile,"Cache saved: ",cache_file,
          " | Time=",round(as.numeric(difftime(
            Sys.time(),t0,units="secs")),1)," sec")
  
  expr
}

## ============================================================
## 7. Main QTL analysis
## ============================================================

run_qtl <- function(qtl_data,qtype,vtype){
  
  prefix <- paste(vtype,qtype,sep=".")
  logfile <- file.path(log_dir,paste0(prefix,".log"))
  writeLines(character(),logfile)
  
  started <- Sys.time()
  log_msg(logfile,"========== START ",prefix," ==========")
  
  ## Filter significant QTLs
  qtl <- copy(qtl_data)
  qtl <- qtl[QTL==qtype & VarType==vtype & !is.na(qval) & qval<min_qval]
  
  if(!nrow(qtl)){
    log_msg(logfile,"No significant QTLs")
    return(NULL)
  }
  
  qtl[,qtl_id:=.I]
  qtl[,feature_id:=if(qtype=="juQTL")
    sub(":[^:]+$","",phenotype_id) else phenotype_id]
  
  log_msg(logfile,"Significant QTL pairs: ",nrow(qtl))
  
  ## Genotype
  geno <- read_genotype(vtype,logfile)
  
  ## Initialize final_dat
  final_dat <- copy(qtl)
  final_dat[,`:=`(
    n_complete=NA_integer_,
    analysis_status="Not processed",
    skip_reason=NA_character_
  )]
  
  if(vtype %in% c("SNV","SV")){
    for(g in 0:2){
      data.table::set(final_dat,j=paste0("n_",g),value=NA_integer_)
      data.table::set(final_dat,j=paste0("mean_usage_",g),value=NA_real_)
      data.table::set(final_dat,j=paste0("median_usage_",g),value=NA_real_)
    }
  } else {
    final_dat[,`:=`(
      n_lowCN=NA_integer_,n_highCN=NA_integer_,
      low_CN=NA_real_,high_CN=NA_real_,
      mean_usage_lowCN=NA_real_,mean_usage_highCN=NA_real_,
      median_usage_lowCN=NA_real_,median_usage_highCN=NA_real_,
      delta_usage=NA_real_
    )]
  }
  
  skip_log <- list()
  pair_log <- list()
  
  add_skip <- function(i,cmp,reason){
    skip_log[[length(skip_log)+1]] <<- data.table(
      qtl_id=qtl$qtl_id[i],
      tissue=qtl$tissue[i],
      phenotype_id=qtl$phenotype_id[i],
      variant_id=qtl$variant_id[i],
      comparison=cmp,reason=reason
    )
  }
  
  add_pair <- function(i,cmp,g1,g2,x1,x2){
    n1 <- length(x1)
    n2 <- length(x2)
    
    if(n1<min_group || n2<min_group){
      add_skip(i,cmp,sprintf(
        "Insufficient samples: n(%s)=%d; n(%s)=%d",
        g1,n1,g2,n2
      ))
      return(invisible(NULL))
    }
    
    pair_log[[length(pair_log)+1]] <<- data.table(
      qtl_id=qtl$qtl_id[i],
      comparison=cmp,
      group1=g1,group2=g2,
      n_group1=n1,n_group2=n2,
      mean_usage_group1=mean(x1),
      mean_usage_group2=mean(x2),
      median_usage_group1=median(x1),
      median_usage_group2=median(x2),
      delta_usage=mean(x2)-mean(x1)
    )
  }
  
  ## Tissue loop
  organs <- unique(qtl$tissue)
  
  for(oi in seq_along(organs)){
    
    org <- organs[oi]
    qi <- which(qtl$tissue==org)
    
    log_msg(logfile,"[Tissue ",oi,"/",length(organs),
            "] ",org," | QTL=",length(qi))
    
    expr <- get_phenotype(org,qtype,logfile)
    
    if(is.null(expr)){
      for(i in qi) add_skip(i,"all","Phenotype file unavailable")
      next
    }
    
    ## Match samples
    if(vtype=="TR"){
      
      donors <- sub("^GTOP-","",colnames(geno))
      
      sample_info <- data.table(
        full_id=colnames(expr),
        donor_id=to_tr_donor(colnames(expr),qtype)
      )
      
      sample_info <- sample_info[
        !is.na(donor_id) & donor_id %in% donors
      ]
      sample_info <- unique(sample_info,by="donor_id")
      
      expr_idx <- match(sample_info$full_id,colnames(expr))
      geno_idx <- match(sample_info$donor_id,donors)
      
    } else {
      
      sample_info <- data.table(
        full_id=colnames(expr),
        geno_id=to_geno_id(colnames(expr))
      )
      
      sample_info <- sample_info[
        !is.na(geno_id) & geno_id %in% rownames(geno)
      ]
      sample_info <- unique(sample_info,by="geno_id")
      
      expr_idx <- match(sample_info$full_id,colnames(expr))
      geno_idx <- match(sample_info$geno_id,rownames(geno))
    }
    
    log_msg(logfile,"Matched samples: ",nrow(sample_info))
    
    if(nrow(sample_info)<min_samples){
      for(i in qi)
        add_skip(i,"all",paste0(
          "Insufficient matched samples: ",nrow(sample_info)
        ))
      next
    }
    
    ## QTL pair loop
    for(k in seq_along(qi)){
      
      i <- qi[k]
      
      if(k==1 || k%%500==0 || k==length(qi))
        log_msg(logfile,"QTL progress: ",k,"/",length(qi))
      
      feature <- qtl$feature_id[i]
      variant <- qtl$variant_id[i]
      
      if(!(feature %in% rownames(expr))){
        add_skip(i,"all","Phenotype not found")
        next
      }
      
      if(vtype=="TR"){
        if(!(variant %in% rownames(geno))){
          add_skip(i,"all","TR not found")
          next
        }
      } else {
        geno_col <- find_variant(geno,variant)
        if(is.na(geno_col)){
          add_skip(i,"all","Variant not found")
          next
        }
      }
      
      ## Extract phenotype and genotype
      x <- as.numeric(expr[feature,expr_idx])
      
      if(vtype=="TR"){
        gt <- as.numeric(geno[variant,geno_idx])
      } else {
        gt <- as.numeric(geno[geno_idx,geno_col])
      }
      
      keep <- is.finite(x) & is.finite(gt)
      x <- x[keep]
      gt <- gt[keep]
      
      data.table::set(final_dat,i,"n_complete",length(x))
      
      if(length(x)<min_samples){
        add_skip(i,"all",paste0(
          "Insufficient complete samples: ",length(x)
        ))
        next
      }
      
      ## SNV / SV comparisons
      if(vtype %in% c("SNV","SV")){
        
        groups <- lapply(0:2,function(g) x[gt==g])
        names(groups) <- as.character(0:2)
        
        for(g in 0:2){
          z <- groups[[as.character(g)]]
          data.table::set(final_dat,i,paste0("n_",g),length(z))
          if(length(z)>0){
            data.table::set(final_dat,i,
                            paste0("mean_usage_",g),mean(z))
            data.table::set(final_dat,i,
                            paste0("median_usage_",g),median(z))
          }
        }
        
        for(cmp in c("0vs1","1vs2","0vs2")){
          g <- strsplit(cmp,"vs",fixed=TRUE)[[1]]
          add_pair(i,cmp,g[1],g[2],
                   groups[[g[1]]],groups[[g[2]]])
        }
        
      } else {
        
        ## TR: compare lower and upper CN categories
        levels_cn <- sort(unique(gt))
        
        if(length(levels_cn)<2){
          add_skip(i,"lowvsHigh","Only one CN level")
          next
        }
        
        n_level <- max(1,floor(
          length(levels_cn)*tr_tail_fraction
        ))
        
        low_cn <- levels_cn[seq_len(n_level)]
        high_cn <- tail(levels_cn,n_level)
        
        low <- x[gt %in% low_cn]
        high <- x[gt %in% high_cn]
        
        data.table::set(final_dat,i,"n_lowCN",length(low))
        data.table::set(final_dat,i,"n_highCN",length(high))
        data.table::set(final_dat,i,"low_CN",min(low_cn))
        data.table::set(final_dat,i,"high_CN",max(high_cn))
        
        if(length(low)>0){
          data.table::set(final_dat,i,"mean_usage_lowCN",mean(low))
          data.table::set(final_dat,i,"median_usage_lowCN",median(low))
        }
        
        if(length(high)>0){
          data.table::set(final_dat,i,"mean_usage_highCN",mean(high))
          data.table::set(final_dat,i,"median_usage_highCN",median(high))
        }
        
        if(length(low)>=min_group && length(high)>=min_group){
          data.table::set(final_dat,i,"delta_usage",
                          mean(high)-mean(low))
        }
        
        add_pair(i,"lowvsHigh","lowCN","highCN",low,high)
      }
    }
  }
  
  ## Best comparison
  pair_dt <- if(length(pair_log)) rbindlist(pair_log) else data.table()
  
  if(nrow(pair_dt)){
    
    best_cmp <- pair_dt[,{
      if(any(comparison=="0vs2"))
        .SD[comparison=="0vs2"][1]
      else
        .SD[which.max(abs(delta_usage))][1]
    },by=qtl_id]
    
    best_dt <- merge(
      final_dat,best_cmp[,.(qtl_id,
                            best_comparison=comparison,
                            best_group1=group1,best_group2=group2,
                            best_delta_usage=delta_usage,
                            best_mean_group1=mean_usage_group1,
                            best_mean_group2=mean_usage_group2,
                            best_median_group1=median_usage_group1,
                            best_median_group2=median_usage_group2,
                            best_n_group1=n_group1,best_n_group2=n_group2)],
      by="qtl_id",all=FALSE,sort=FALSE
    )
    
    final_dat[,analysis_status:="Skipped"]
    final_dat[qtl_id %in% best_cmp$qtl_id,
              analysis_status:="Success"]
    
  } else {
    
    best_dt <- final_dat[0]
    final_dat[,analysis_status:="Skipped"]
  }
  
  ## Skip reasons
  skip_reason <- if(length(skip_log))
    rbindlist(skip_log,fill=TRUE) else data.table()
  
  if(nrow(skip_reason)){
    skip_summary <- skip_reason[,.(skip_reason=paste(
      unique(paste0(comparison,": ",reason)),
      collapse="; "
    )),by=qtl_id]
    
    final_dat[skip_summary,
              skip_reason:=i.skip_reason,on="qtl_id"]
  }
  
  
  ## Save outputs
  log_msg(logfile,"Saving final_dat")
  fwrite(final_dat,file.path(result_dir,paste0(prefix,".final_dat.txt")))
  
  log_msg(logfile,"Saving best_dt")
  fwrite(best_dt,file.path(result_dir,paste0(prefix,".best_dt.txt")))
  
  log_msg(logfile,"Saving skip_reason")
  fwrite(skip_reason,file.path(result_dir,paste0(prefix,".skip_reason.txt")))
  
  elapsed <- round(as.numeric(difftime(
    Sys.time(),started,units="mins")),2)
  
  log_msg(logfile,"FINISHED ",prefix,
          " | Original=",nrow(final_dat),
          " | Successful=",nrow(best_dt),
          " | Skipped=",nrow(skip_reason),
          " | Time=",elapsed," min")
  
  invisible(list(
    final_dat=final_dat,
    best_dt=best_dt,
    skip_reason=skip_reason,
  ))
}

## ============================================================
## 8. Run six combinations in parallel
## ============================================================

jobs <- CJ(
  qtl_type=c("juQTL","tuQTL"),
  var_type=c("SNV","SV","TR")
)

run_one <- function(job){
  q <- job$qtl_type
  v <- job$var_type
  
  tryCatch(
    run_qtl(qtl_list[[q]],q,v),
    error=function(e){
      logfile <- file.path(log_dir,
                           paste0(v,".",q,".log"))
      log_msg(logfile,"ERROR: ",conditionMessage(e))
      NULL
    }
  )
}

job_list <- lapply(seq_len(nrow(jobs)),function(i) jobs[i])

if(.Platform$OS.type=="unix" && N_WORKERS>1){
  results <- mclapply(
    job_list,run_one,
    mc.cores=N_WORKERS,
    mc.preschedule=FALSE
  )
} else {
  results <- lapply(job_list,run_one)
}

names(results) <- paste(jobs$var_type,jobs$qtl_type,sep=".")


# summary -----------------------------------------------------------------

library(data.table)

## 1. Input and output
indir <- "/Results"
outdir <- file.path(dirname(indir),"Results_delta_summary")
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
files <- list.files(indir,pattern="\\..*\\.final_dat\\.txt$",full.names=TRUE)

## 2. Calculate preferred and maximum absolute differences
get_delta <- function(d,cols,labels){
  x <- lapply(cols,function(z){ if(z %in% names(d)) as.numeric(d[[z]]) else rep(NA_real_,nrow(d)) })
  x <- as.data.table(setNames(x,labels))
  ## Prefer 0_vs_2; otherwise select the largest absolute difference
  preferred <- x[["0_vs_2"]]
  preferred[!is.finite(preferred)] <- NA_real_
  
  fallback <- cbind(x[["0_vs_1"]],x[["1_vs_2"]])
  fallback[!is.finite(fallback)] <- NA_real_
  
  idx <- max.col(abs(fallback),ties.method="first")
  fallback_delta <- fallback[cbind(seq_len(nrow(d)),idx)]
  fallback_delta[rowSums(is.finite(fallback))==0] <- NA_real_
  
  delta <- preferred
  use_fallback <- is.na(delta)
  delta[use_fallback] <- fallback_delta[use_fallback]
  
  ## Maximum absolute difference across all three comparisons
  all_delta <- as.matrix(x)
  all_delta[!is.finite(all_delta)] <- NA_real_
  max_abs <- apply(abs(all_delta),1,function(z){ if(all(is.na(z))) NA_real_ else max(z,na.rm=TRUE)})
  
  max_idx <- max.col(replace(abs(all_delta),is.na(all_delta),-Inf), ties.method="first")
  max_label <- labels[max_idx]
  max_label[is.na(max_abs)] <- NA_character_
  
  list(delta=delta,max_abs=max_abs,max_label=max_label,
       comparisons=x)
}

## 3. Process SNV / SV
process_snv_sv <- function(d){
  
  ## Calculate pairwise mean differences
  d[,`:=`(
    delta_mean_0_vs_1=mean_usage_1-mean_usage_0,
    delta_mean_1_vs_2=mean_usage_2-mean_usage_1,
    delta_mean_0_vs_2=mean_usage_2-mean_usage_0,
    delta_median_0_vs_1=median_usage_1-median_usage_0,
    delta_median_1_vs_2=median_usage_2-median_usage_1,
    delta_median_0_vs_2=median_usage_2-median_usage_0
  )]
  
  ## Select preferred difference and maximum absolute difference
  get_effect <- function(x){
    mat <- as.matrix(x)
    storage.mode(mat) <- "numeric"
    mat[!is.finite(mat)] <- NA_real_
    
    ## Prefer 0_vs_2; otherwise select the largest absolute difference
    delta <- mat[,3]
    idx <- max.col(replace(abs(mat),is.na(mat),-Inf),
                   ties.method="first")
    max_delta <- apply(abs(mat),1,function(z){
      if(all(is.na(z))) NA_real_ else max(z,na.rm=TRUE)
    })
    
    fallback <- is.na(delta)
    delta[fallback] <- mat[cbind(which(fallback),idx[fallback])]
    delta[!is.finite(delta)] <- NA_real_
    
    label <- c("0_vs_1","1_vs_2","0_vs_2")[idx]
    label[is.na(max_delta)] <- NA_character_
    
    list(delta=delta,max_delta=max_delta,label=label)
  }
  
  ## Mean usage
  m <- get_effect(d[,.(delta_mean_0_vs_1,
                       delta_mean_1_vs_2,
                       delta_mean_0_vs_2)])
  
  d[,`:=`(
    delta_mean_usage=m$delta,
    delta_max_usage=m$max_delta,
    max_delta_mean_usage=m$label
  )]
  
  ## Median usage
  md <- get_effect(d[,.(delta_median_0_vs_1,
                        delta_median_1_vs_2,
                        delta_median_0_vs_2)])
  
  d[,`:=`(
    delta_median_usage=md$delta,
    delta_max_median_usage=md$max_delta,
    max_delta_median_usage=md$label
  )]
  
  d
}

## 4. Process TR
process_tr <- function(d){
  
  required <- c("mean_usage_lowCN","mean_usage_highCN", "median_usage_lowCN","median_usage_highCN")
  missing_cols <- setdiff(required,names(d))
  if(length(missing_cols))
    stop("Missing TR columns: ",paste(missing_cols,collapse=", "))
  
  d[,`:=`(
    delta_mean_usage=mean_usage_highCN-mean_usage_lowCN,
    delta_median_usage=median_usage_highCN-median_usage_lowCN)]
  
  d
}

## 5. Read and process all files
result_list <- list()
for(f in files){
  
  type <- strsplit(basename(f),"\\.")[[1]][1]
  message("Processing: ",basename(f))
  
  d <- fread(f)
  
  if(type %in% c("SNV","SV")){
    d <- process_snv_sv(d)
  } else if(type=="TR"){
    d <- process_tr(d)
  } else {
    warning("Unknown variant type: ",type)
    next
  }
  
  result_list[[type]] <- c(result_list[[type]],list(d))
  
  fwrite(d,file.path(
    outdir,
    paste0(sub("\\.final_dat\\.txt$","",basename(f)),
           ".delta.txt")
  ),sep="\t")
}







