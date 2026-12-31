# Copy this file to config.sh and replace /path/to/... with your own paths.
# Users must provide their own input datasets, reference panels, and software.
# Data files and machine-specific paths are NOT supplied with this pipeline.
# Use absolute paths. Environment variables, if already set, take precedence.

# USER-PROVIDED: existing working directory for intermediate files and results.
export QTL_WORKDIR="${QTL_WORKDIR:-/path/to/your/qtl_replication_run}"

# USER-PROVIDED: tissue mapping TSV.
# Columns in order: ourtissueID, GTExtissueID.
export TISSUE_INFO_FILE="${TISSUE_INFO_FILE:-/path/to/your/tissue.info.txt}"

# USER-PROVIDED: GTEx eGene/lead files, named {GTEx_tissue}.<...>.egenes.txt.gz.
export GTEX_EGENE_DIR="${GTEX_EGENE_DIR:-/path/to/your/GTEx_Analysis_v8_eQTL}"

# USER-PROVIDED: GTOP permutation files, named {GTOP_tissue}.perm.cis_qtl.txt.gz.
# The original extraction assumes gene ID in column 1 and qval in column 18.
export GTOP_PERM_DIR="${GTOP_PERM_DIR:-/path/to/your/GTOP/permutation}"

# USER-PROVIDED: nominal association directories, with original column headers.
# GTEx files: {GTEx_tissue}.allpairs_addrsid.txt.gz
# GTOP files: {GTOP_tissue}.cis_eQTL.all_pairs.txt.gz
export GTEX_NOMINAL_DIR="${GTEX_NOMINAL_DIR:-/path/to/your/GTEx/All_associations}"
export GTOP_NOMINAL_DIR="${GTOP_NOMINAL_DIR:-/path/to/your/GTOP/cis_QTL}"

# USER-PROVIDED: files whose headers define the nominal column names/order.
# Defaults use Whole_Blood files in your own nominal directories above.
export GTEX_HEADER_FILE="${GTEX_HEADER_FILE:-$GTEX_NOMINAL_DIR/Whole_Blood.allpairs_addrsid.txt.gz}"
export GTOP_HEADER_FILE="${GTOP_HEADER_FILE:-$GTOP_NOMINAL_DIR/Whole_Blood.cis_eQTL.all_pairs.txt.gz}"

# USER-PROVIDED: variant annotations matching the GTOP association variant IDs.
# Both need #CHROM, POS, ID, REF, ALT; preserve the genome build used in the data.
# PVAR: used for GTOP LD input and GTEx-lead-to-GTOP matching.
# VCF: used for GTOP-lead-to-GTEx matching (first five columns are read).
export GTOP_PVAR_FILE="${GTOP_PVAR_FILE:-/path/to/your/GTOP.genotypes.pvar}"
export GTOP_VCF_FILE="${GTOP_VCF_FILE:-/path/to/your/GTOP.variants.vcf.gz}"

# USER-PROVIDED: ancestry-matched reference PLINK prefixes, WITHOUT extensions.
# Each prefix must have .bed, .bim and .fam files.
# BIM SNP IDs must use the chr_pos_allele1_allele2 convention of the original code
# (without the 'chr' prefix); use the same genome build as the association data.
export EAS_REF_PREFIX="${EAS_REF_PREFIX:-/path/to/your/1000G.EAS}"
export EUR_REF_PREFIX="${EUR_REF_PREFIX:-/path/to/your/1000G.EUR}"

# USER-PROVIDED: installed software. Use a command on PATH or an absolute path.
# Separate PLINK settings retain the option to use the original two executables.
export RSCRIPT="${RSCRIPT:-Rscript}"
export PLINK_EAS="${PLINK_EAS:-plink}"
export PLINK_EUR="${PLINK_EUR:-plink}"

