## Generate simulated phenotype for K causal SNVs, where K=1,2,3
## Required input files: 1) a table containing genotypes of all variants within 1Mb of target locus (eVar_GT.vcf);
## Required input files: 2) a variant classes annotation file (eVar.anno) describing the classes (SNV/SV/TR) of variants in the genotype table 
## Required input files: 3) a table containing LD value between each SV/TR and each SNV (SNV_SV_TR_LD_R2_N.txt) within eVar_GT.vcf
## Required input files: 4) a table (three columns: PID/FID/expression) containing gene expression (normalized) of the tested gene in each sample (row)
## Required input files: 5) a table containing covariates information that used for QTL mapping in the tested tissue (e.g Adipose.covariates.txt)

## Run the pipeline for each locus separately: Rscript multi_causal_simulation.R -t [tissue] -g [gene]
## Create a directory for each locus (named by gene id) prior executing the pipeline and make sure the input files 1), 2), 3) and 4) were ready in that directory

library(optparse)

option_list <- list(
	make_option(c("-t","--tissue"),type="character",default="NA",action="store",help="specify a tissue"),
	make_option(c("-g","--gene"),type="character",default="NA",action="store",help="specify a gene")

)

opt <- parse_args(OptionParser(option_list=option_list,usage="usage: %prog [options]"))

library(data.table)
library(dplyr)
library(magrittr)

# ============================================================
# 0. Parameters
# ============================================================
setwd("/Path/to/multi_causal_simulation/")
input_dir  <- paste0("./output/Joint/",opt$tissue,"/",opt$gene,"/")
output_dir  <- paste0("./output/Joint/",opt$tissue,"/",opt$gene,"/")

#dir.create(
#  output_dir,
#  showWarnings = FALSE,
#  recursive = TRUE
#)

COV_FILE <- paste0("./input/",opt$tissue,".covariates.txt")

N_REP <- 100

# Number of causal SNVs
CAUSAL_K <- c(1, 2, 3)

# Target heritability
H2 <- 0.10

# Minimum number of individuals for LD estimation
MIN_LD_N <- 120

# LD bins
LD_BINS <- list(
  LD_0_02 = c(0.0, 0.2),
  LD_02_05 = c(0.2, 0.5),
  LD_05_08 = c(0.5, 0.8),
  LD_08_10 = c(0.8, 1.000001)
)

# Reproducibility
set.seed(20261208)


# ============================================================
# 1. Read covariates
# ============================================================

cov_dt <- fread(COV_FILE)

# First column: covariate names
# Remaining columns: individual IDs

cov_names <- cov_dt[[1]]

cov_mat <- as.matrix(
  cov_dt[, -1, with = FALSE]
)

storage.mode(cov_mat) <- "numeric"

rownames(cov_mat) <- cov_names

# Transpose:
# Rows = individuals
# Columns = covariates

cov_mat <- t(cov_mat)

cat("Number of individuals:", nrow(cov_mat), "\n")
cat("Number of covariates:", ncol(cov_mat), "\n")


# ============================================================
# 2. Read one gene
# ============================================================

read_gene_data <- function(gene_dir) {

  gene_id <- basename(gene_dir)

  gt_file <- file.path(gene_dir, "eVar_GT.vcf")
  ann_file <- file.path(gene_dir, "eVar.ann")
  ld_file <- file.path(
    gene_dir,
    "SNV_SV_TR_LD_R2_N.txt"
  )
  phen_file <- file.path(gene_dir, "expr.phen")

  required_files <- c(
    gt_file,
    ann_file,
    ld_file,
    phen_file
  )

  if (!all(file.exists(required_files))) {
    warning("Missing files: ", gene_id)
    return(NULL)
  }

  # ----------------------------------------
  # Genotype matrix
  # ----------------------------------------

  gt <- fread(
    gt_file,
    na.strings = c("NA", ".", "")
  )

  setnames(gt, 1, "ID")

  sample_ids <- setdiff(names(gt), "ID")

  G <- as.matrix(
    gt[, ..sample_ids]
  )

  storage.mode(G) <- "numeric"

  rownames(G) <- gt$ID

  # ----------------------------------------
  # Annotation
  # ----------------------------------------

  ann <- fread(ann_file)

  ann <- unique(ann, by = "ID")

  # ----------------------------------------
  # LD
  # ----------------------------------------

  ld <- fread(ld_file)

  # ----------------------------------------
  # Expression phenotype
  # ----------------------------------------

  phen <- fread(phen_file)

  phen <- phen[, 1:3]

  setnames(
    phen,
    c("FID", "IID", "EXPR")
  )

  phen[, EXPR := as.numeric(EXPR)]

  # ----------------------------------------
  # Match individuals
  # ----------------------------------------

  common_ids <- Reduce(
    intersect,
    list(
      sample_ids,
      rownames(cov_mat),
      phen$IID
    )
  )

  # Retain original genotype sample order
  common_ids <- sample_ids[
    sample_ids %in% common_ids
  ]

  if (length(common_ids) < 30) {
    warning("Too few individuals: ", gene_id)
    return(NULL)
  }

  # Reorder all data
  G <- G[, common_ids, drop = FALSE]

  C <- cov_mat[
    common_ids,
    ,
    drop = FALSE
  ]

  phen <- phen[
    match(common_ids, IID)
  ]

  # Remove individuals with missing expression
  valid_phen <- is.finite(phen$EXPR)

  G <- G[, valid_phen, drop = FALSE]

  C <- C[valid_phen, , drop = FALSE]

  phen <- phen[valid_phen]

  # Match variants
  ann <- ann[
    ID %in% rownames(G) &
      varType %in% c("SNV", "SV", "TR")
  ]

  G <- G[
    ann$ID,
    ,
    drop = FALSE
  ]

  # Match LD
  ld <- ld[
    SNV %in% ann[varType == "SNV", ID] &
      SV_TR %in% ann[
        varType %in% c("SV", "TR"),
        ID
      ]
  ]

  return(list(
    gene_id = gene_id,
    G = G,
    ann = ann,
    ld = ld,
    C = C,
    phen = phen,
    sample_ids = common_ids[valid_phen]
  ))
}


# ============================================================
# 3. Prepare covariate design matrix
# ============================================================

prepare_covariates <- function(C) {

  C <- as.data.frame(C)

  # Remove covariates with missing values
  # and zero variance

  keep <- vapply(
    C,
    function(x) {
      all(is.finite(x)) &&
        length(unique(x)) > 1
    },
    logical(1)
  )

  C <- C[, keep, drop = FALSE]

  # Add intercept
  X <- model.matrix(
    ~ .,
    data = C
  )

  # Remove linearly dependent columns
  q <- qr(X)

  X <- X[
    ,
    q$pivot[seq_len(q$rank)],
    drop = FALSE
  ]

  return(X)
}


# ============================================================
# 4. Select causal SNVs
# ============================================================

select_causal_snvs <- function(
    ld_target,
    k,
    ld_range
) {

  candidates <- ld_target[
    is.finite(R2) &
      R2 >= ld_range[1] &
      R2 < ld_range[2] &
      N >= MIN_LD_N
  ]

  candidates <- unique(candidates$SNV)

  if (length(candidates) < k) {
    return(NULL)
  }

  sample(
    candidates,
    size = k,
    replace = FALSE
  )
}


# ============================================================
# 5. Generate simulated phenotype
# ============================================================

generate_phenotype <- function(
    G,
    causal_snvs,
    C,
    expression,
    h2 = 0.10
) {

  # ----------------------------------------
  # 5.1 Covariate contribution
  # ----------------------------------------

  fit_cov <- lm.fit(
    x = C,
    y = expression
  )

  fitted_cov <- as.numeric(
    fit_cov$fitted.values
  )

  residual <- as.numeric(
    fit_cov$residuals
  )

  # ----------------------------------------
  # 5.2 Randomly permute residuals
  # ----------------------------------------

  residual <- sample(residual)

  # ----------------------------------------
  # 5.3 Extract causal SNV genotypes
  # ----------------------------------------

  # Rows = individuals
  # Columns = causal SNVs

  X <- t(
    G[
      causal_snvs,
      ,
      drop = FALSE
    ]
  )

  # Mean imputation for missing SNV genotypes
  for (j in seq_len(ncol(X))) {

    x <- X[, j]

    if (all(!is.finite(x))) {
      return(NULL)
    }

    x[!is.finite(x)] <- mean(
      x[is.finite(x)]
    )

    X[, j] <- x
  }

  # ----------------------------------------
  # 5.4 Standardize SNV genotypes
  # ----------------------------------------

  X <- scale(X)

  if (any(!is.finite(X))) {
    return(NULL)
  }

  # ----------------------------------------
  # 5.5 Generate SNV effect sizes
  # ----------------------------------------

  beta <- rnorm(
    ncol(X),
    mean = 0,
    sd = 1
  )

  # Genetic component
  genetic_signal <- as.numeric(
    X %*% beta
  )

  genetic_signal <- genetic_signal -
    mean(genetic_signal)

  # ----------------------------------------
  # 5.6 Scale genetic component
  # ----------------------------------------

  signal_sd <- sd(genetic_signal)

  residual_sd <- sd(residual)

  if (!is.finite(signal_sd) ||
      signal_sd == 0 ||
      !is.finite(residual_sd) ||
      residual_sd == 0) {
    return(NULL)
  }

  genetic_signal <- genetic_signal /
    signal_sd *
    residual_sd *
    sqrt(h2 / (1 - h2))

  # ----------------------------------------
  # 5.7 Generate final phenotype
  # ----------------------------------------

  y_sim <- fitted_cov +
    genetic_signal +
    residual

  return(list(
    y = as.numeric(y_sim),
    beta = beta
  ))
}


# ============================================================
# 6. Main simulation pipeline
# ============================================================

#gene_dirs <- list.dirs(
#  input_dir,
#  recursive = FALSE,
#  full.names = TRUE
#)
gene_dirs <- input_dir

cat(
	"Processing gene directory:", gene_dirs,"\n"
)

for (gene_dir in gene_dirs) {

  gene_id <- basename(gene_dir)

  cat("\nProcessing:", gene_id, "\n")

  # ----------------------------------------
  # 6.1 Read gene data
  # ----------------------------------------

  dat <- read_gene_data(gene_dir)

  if (is.null(dat)) next

  G <- dat$G

  ann <- dat$ann

  ld <- dat$ld

  expression <- dat$phen$EXPR

  C <- prepare_covariates(dat$C)

  # ----------------------------------------
  # 6.2 Prepare output directory
  # ----------------------------------------

 # gene_out <- file.path(
 #   output_dir,
 #   gene_id
 # )
  gene_out <- output_dir

  dir.create(
    gene_out,
    showWarnings = FALSE,
    recursive = TRUE
  )

  # ----------------------------------------
  # 6.3 Identify target SV/TR
  # ----------------------------------------

  target_ids <- unique(
    ld$SV_TR
  )

  target_ids <- intersect(
    target_ids,
    ann[
      varType %in% c("SV", "TR"),
      ID
    ]
  )

  if (length(target_ids) == 0) {
    warning("No target SV/TR: ", gene_id)
    next
  }

  # ----------------------------------------
  # 6.4 Generate 100 replicates
  # ----------------------------------------

  for (rep_id in seq_len(N_REP)) {

    # Randomly select causal SNV number
    k <- sample(
      CAUSAL_K,
      size = 1
    )

    # Randomly select target SV/TR
    target_id <- sample(
      target_ids,
      size = 1
    )

    # Randomly select LD bin
    bin_name <- sample(
      names(LD_BINS),
      size = 1
    )

    ld_range <- LD_BINS[[bin_name]]

    ld_target <- ld[
      SV_TR == target_id
    ]

    # Select causal SNVs
    causal_snvs <- select_causal_snvs(
      ld_target = ld_target,
      k = k,
      ld_range = ld_range
    )

    if (is.null(causal_snvs)) {
      cat(
        "Replicate", rep_id,
        ": insufficient causal SNVs, skipped\n"
      )
      next
    }

    # Generate phenotype
    sim <- generate_phenotype(
      G = G,
      causal_snvs = causal_snvs,
      C = C,
      expression = expression,
      h2 = H2
    )

    if (is.null(sim)) {
      next
    }

    # --------------------------------------
    # 6.5 Export phenotype
    # --------------------------------------

    output_phen <- data.table(
      FID = dat$phen$FID,
      IID = dat$phen$IID,
      EXPR = sim$y
    )

    output_file <- file.path(
      gene_out,
      paste0(
        "expr.pheno_r",
        rep_id
      )
    )

    fwrite(
      output_phen,
      file = output_file,
      sep = "\t",
      col.names = FALSE
    )

    # --------------------------------------
    # 6.6 Save simulation metadata
    # --------------------------------------

    metadata <- data.table(
      gene = gene_id,
      replicate = rep_id,
      target = target_id,
      LD_bin = bin_name,
      k_causal = k,
      causal_SNVS = paste(
        causal_snvs,
        collapse = ";"
      ),
      causal_beta = paste(
        round(sim$beta, 6),
        collapse = ";"
      ),
      h2 = H2
    )

    fwrite(
      metadata,
      file = file.path(
        gene_out,
        "simulation_metadata.txt"
      ),
      sep = "\t",
      append = file.exists(
        file.path(
          gene_out,
          "simulation_metadata.txt"
        )
      )
    )

  }

  cat(
    "Finished:", gene_id, "\n"
  )
}

cat("\nAll phenotype simulations completed!\n")

