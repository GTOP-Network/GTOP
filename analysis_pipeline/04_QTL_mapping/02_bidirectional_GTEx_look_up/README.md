# Bidirectional GTEx–GTOP lead eQTL lookup

This pipeline calculates signed LD, extracts nominal associations, performs reciprocal lead-variant lookups, and harmonizes replication effects to the discovery lead effect allele. It does not generate plots or calculate correlations.

**Users must provide their own input datasets, ancestry-matched LD reference panels, and installed software. These data and machine-specific paths are not supplied with the pipeline.** Configure all paths in your own `config.sh`; do not edit paths separately in the analysis scripts.

## Configure your paths

```bash
cp config.example.sh config.sh
# Edit config.sh and replace every /path/to/... placeholder with your own path.
bash run.sh --help
```

Use absolute paths. Create your working directory before running. `config.sh` is excluded by `.gitignore`; publish `config.example.sh`, not your local configuration. To use a configuration elsewhere, set `QTL_CONFIG=/absolute/path/to/your/config.sh`. Exported environment variables take precedence over the defaults in the example configuration.

| Configuration variable | What the user must provide | Used by |
|---|---|---|
| `QTL_WORKDIR` | Existing working directory for intermediate files and results | All analysis stages |
| `TISSUE_INFO_FILE` | Tissue mapping TSV | Nominal extraction and matching |
| `GTEX_EGENE_DIR` | Directory of GTEx `*.egenes.txt.gz` files | GTEx lead selection and matching |
| `GTOP_PERM_DIR` | Directory of `{tissue}.perm.cis_qtl.txt.gz` files | GTOP lead selection, extraction and matching |
| `GTEX_NOMINAL_DIR` | Directory of `{tissue}.allpairs_addrsid.txt.gz` files | Nominal extraction |
| `GTOP_NOMINAL_DIR` | Directory of `{tissue}.cis_eQTL.all_pairs.txt.gz` files | Nominal extraction |
| `GTEX_HEADER_FILE` / `GTOP_HEADER_FILE` | Files with column headers in the same order as the corresponding nominal files | Assigning column names to extracted data |
| `GTOP_PVAR_FILE` | PVAR annotation matching the GTOP variant IDs | GTOP LD input and GTEx-to-GTOP matching |
| `GTOP_VCF_FILE` | VCF annotation matching the GTOP variant IDs | GTOP-to-GTEx matching |
| `EAS_REF_PREFIX` / `EUR_REF_PREFIX` | PLINK reference prefixes, without `.bed/.bim/.fam` extensions | LD calculation; EAS BIM is also read during matching |
| `RSCRIPT` | Installed Rscript command or absolute executable path | R stages |
| `PLINK_EAS` / `PLINK_EUR` | Installed PLINK commands or absolute executable paths | LD calculation |


The header-file settings default to the Whole_Blood files inside your nominal directories. Change them if you use another file with the same column layout.

## Input requirements

The existing parsing and matching conventions are retained; this is not a general converter for arbitrary QTL formats.

- The tissue mapping file must have four columns in this order: tissue code, `ourtissueID`, `GTExtissueID`, `GMTiponly`. The last three column names are used by the R scripts; the shell script reads all four by position. Matched tissues have `GMTiponly = no`.
- GTEx eGene files provide `gene_id`, `variant_id`, `variant_pos`, `chr`, `rs_id_dbSNP151_GRCh38p7`, `qval`, `pval_nominal`, `slope`, and `slope_se`.
- GTOP permutation files provide `phenotype_id`, `variant_id`, `qval`, `pval_nominal`, `slope`, and `slope_se`. The original shell extraction additionally assumes gene ID in column 1 and qval in column 18.
- GTEx nominal files provide `gene_id`, `variant_id`, `pval_nominal`, `slope`, and `slope_se`. GTOP nominal files use `phenotype_id` instead of `gene_id`. Extracted files are headerless and retain their original column order.
- GTEx variants use the `chr_pos_REF_ALT_b38` format. GTOP annotation supplies `#CHROM`, `POS`, `ID`, `REF`, and `ALT`; `ID` must match the association variant IDs. Annotation chromosome names must follow the original `chr`-prefixed convention. The existing Ensembl-version parsing is retained.
- Reference BIM SNP IDs use `chromosome_position_allele1_allele2`, without the `chr` prefix. Provide all three PLINK files for each prefix. Inputs must use compatible genomic coordinates; the pipeline does not perform genome-build conversion.
- The original code assumes QTL slopes are ALT-coded and that the signed-LD allele coding corresponds to the reference A1/A2 information used for harmonization.

Tissue selection remains as in the original scripts. GTEx lead analysis uses visceral adipose, adrenal gland, liver, skeletal muscle, pancreas, non-sun-exposed suprapubic skin, spleen and whole blood. Matching excludes subcutaneous adipose and sun-exposed lower-leg skin. Changing these choices is an analysis change, not a path configuration change.

## Run

Required software: Bash, `pigz`, PLINK with support for the original `--r gz` command, R, and the R packages `data.table`, `future.apply`, `tidyverse`, and `vroom`. No environment or package versions are automatically installed or pinned.

```bash
bash run.sh check
bash run.sh all
```

`check` parses the R files and checks the R packages; it does not validate all input datasets or run PLINK. It can run before a configuration file has been created.

`all` runs the following stages in order:

1. GTEx leads in the EAS LD reference, then GTOP leads in the EUR LD reference.
2. Extract target-cohort nominal associations for the discovery eGenes.
3. GTEx-lead-to-GTOP matching, then GTOP-lead-to-GTEx matching.

Individual stages are available:

```bash
bash run.sh ld
bash run.sh extract
bash run.sh match
```

If you already have the signed LD tables and extracted nominal files in the expected locations under `QTL_WORKDIR`, run `match` directly. Complete LD caches (including metadata and successful PLINK status) and existing nominal files can be reused. The entry point refuses to overwrite existing matching tables. Use a new working directory for a new analysis. Always use the entry point to benefit from these checks.

## Preserved calculations

- Discovery selection: `qval < 0.05`.
- PLINK parameters: `--r gz`, `--ld-window-kb 1000`, `--ld-window 999999`, `--ld-window-r2 0.6`; 12 parallel workers.
- Final proxy threshold: `LD_r2 >= 0.8`.
- Best proxy: highest `LD_r2`, then highest `abs(LD_r)`, taking the first row after sorting, within the same gene and discovery lead.
- GTEx-to-GTOP direct matching uses gene and variant ID. GTOP-to-GTEx additionally retains the original position-based REF/ALT-reversal handling.
- Direct results take precedence. Proxy beta and z-score are multiplied by `lead_allele_sign * sign(LD_r) * proxy_allele_sign`; standard errors are not flipped.
- The original missing-data classification, joins, deduplication and output column selections are preserved. No replication-significance, effect-direction or slope-range filter is added.

Effects are harmonized to the discovery lead effect allele, assumed to be ALT. **Expression-increasing allele alignment is not performed here.** If required for downstream correlations, apply that as a separate step to the matched effects.

## Outputs

All paths below are relative to your `QTL_WORKDIR`. Original basenames, delimiters, compression and table column selections are retained. Directories named `fig_*` contain data tables, not plots.

| Output | Path | Relevant columns |
|---|---|---|
| GTEx lead signed LD in EAS | `output/GTEx_leadvariant_output_ld_1000G_EAS_chrpos/all_chr.signed_r.ld.tsv.gz` | `LD_r`, `LD_r2`, reference alleles |
| GTOP lead signed LD in EUR | `output/GTOP_leadvariant_output_ld_1000G_EUR_whole_bfile/all_chr.signed_r.ld.tsv.gz` | Same as above |
| GTEx-to-GTOP nominal extraction | `output/GTEx_discovery/GTOP_nominal/{GTOP_tissue}.{GTEx_tissue}.txt.gz` | Original nominal columns, without a header |
| GTOP-to-GTEx nominal extraction | `output/GTOP_discovery/GTEx_nominal/{GTOP_tissue}.{GTEx_tissue}.txt.gz` | Original nominal columns, without a header |
| GTEx-to-GTOP tissue result | `fig_GTExLead_in_GTOP/{GTOP_tissue}.{GTEx_tissue}.GTExLead.in_EAS.slope.with_proxy.allele_harmonized.txt` | Discovery: `slopegtex`; replication: `slopeeas_final` |
| GTOP-to-GTEx tissue result | `fig_GTOPLead_in_GTEx/{GTOP_tissue}.{GTEx_tissue}.leadqtl.slope.plot.with_proxy.allele_harmonized.txt` | Discovery: `slopegmtip`; replication: `slopegtex_final` |
| GTEx-to-GTOP match counts | `fig_GTExLead_in_GTOP/all_tissues.GTExLead_in_EAS.match_type.summary.txt` | Match-type counts and proportions |
| GTOP-to-GTEx combined rows | `fig_GTOPLead_in_GTEx/all_tissues.GTOPLead_in_EUR.slope_plot_list.with_proxy.allele_harmonized.txt` | Original rows with both slopes non-missing |
| Legacy GTOP-to-GTEx summary filename | `fig_GTOPLead_in_GTEx/all_tissues.gtex_match_type.summary.txt` | **Contains combined detailed rows, as in the original code, despite its name** |

LD metadata/status files and the original gene-list files are also generated.

