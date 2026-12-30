# GTOP Figure Generation

This directory contains the R scripts and processed input files used to generate the main, extended, and supplementary figures for the GTOP Phase-I manuscript.

## Directory structure

```text
figure_generation/
├── Figure_1/
├── Figure_2/
├── Figure_3/
├── Figure_4/
├── Figure_5/
├── Figure_6/
├── Extended_Figures/
└── Supp_Figures/
```

## Main figures

| Figure | Script | Main content |
|---|---|---|
| Figure 1 | `Figure_1/Figure1.R` | Population/sample structure and genome-wide genetic variation |
| Figure 2 | `Figure_2/Figure2.R` | Long-read transcriptome characterization, peptide support, and ASE/ASTS |
| Figure 3 | `Figure_3/Figure3.R` | Molecular QTL landscape across variant classes |
| Figure 4 | `Figure_4/Figure4.R` | Population-specific QTLs, fine-mapping, frequency-differentiated QTLs, and eQTL portability |
| Figure 5 | `Figure_5/Figure5.R` | SV/TR tagging and joint fine-mapping |
| Figure 6 | `Figure_6/Figure6.R` | Disease association, enrichment, colocalization, and SV/TR disease-related signals |

### Figure 1

Covers genotype PCA, RNA-seq sample structure, tissue clustering, variant number/length summaries, per-genome variant counts, SV comparisons, and LRS/SRS TR comparisons.

### Figure 2

Covers long-/short-read sample structure, novel transcript discovery, SQANTI3 annotation/coding status, alternative splicing, transcript tissue breadth, peptide support, WGCNA/GO analysis, and ASE/ASTS summaries.

### Figure 3

Covers eQTL/sQTL summaries, fine-mapped QTL distance to TSS, GTOP–GTEx effect-size comparison, eGene sharing across variant classes, SV effect size versus length, pathogenic TR-QTLs, representative junction signals, and MASH-based analyses.

### Figure 4

Covers credible-set size/PIP comparisons, frequency-differentiated QTLs, representative fdQTL loci, and eQTL portability.

### Figure 5

Evaluates SV/TR tagging by small variants, poorly tagged signals, and the composition/enrichment of joint fine-mapping credible sets.

### Figure 6

Integrates S-LDSC enrichment, GWAS/QTL colocalization, comparisons with GTEx/JCTF/MAGE, GTOP-specific signals, GWAS enrichment, rare-variant analyses, disease-associated SV/TR signals, and representative SV-associated loci.

## Extended figures

| Figure | Main content |
|---|---|
| Extended Figure 1 | Genetic variation and pathogenic TR-related analyses |
| Extended Figure 2 | Additional long-read/short-read transcriptome characterization |
| Extended Figure 3 | Long-read ASE and ASTS analyses |
| Extended Figure 4 | Molecular QTL characteristics and functional enrichment |
| Extended Figure 5 | QTL tissue sharing and tissue specificity |
| Extended Figure 6 | Cross-ancestry fine-mapping and MPRA-related analyses |
| Extended Figure 7 | Frequency-differentiated sQTLs and mash-based eQTL portability |
| Extended Figure 8 | SV-sQTL and TR-sQTL signals poorly tagged by small variants |
| Extended Figure 9 | SMR and GWAS/QTL colocalization analyses |

## Supplementary figures

`Supp_Figures/` contains the plotting scripts currently distributed for Supplementary Figures 2–42. The repository does not necessarily contain a script for every integer in that range; the table below reflects the scripts actually included.

| Figure | Description |
|---|---|
| S2 | Whole-genome sequencing statistics |
| S3 | Quality control of short-read RNA-seq datasets |
| S4 | Quality of long-read RNA sequencing |
| S5 | ADMIXTURE ancestry components |
| S6 | Comparison of variant detection by long- and short-read sequencing |
| S7 | Variant discovery and genomic variation |
| S8 | Genomic annotation of variant classes based on VEP |
| S11 | Consensus transcript discovery using seven tools |
| S12 | Transcript discovery and filtering |
| S13 | Effects of sampling depth and expression level on transcript tissue-distribution analyses |
| S15 | Peptide support and predicted protein structures |
| S16 | Consistency of gene and transcript expression quantification across RNA sequencing platforms |
| S17 | Increased sequencing depth in GTOP enables improved detection of genes and transcripts |
| S18 | Transcript-level co-expression modules |
| S19 | Comparison of genotype phasing using long-read and short-read WGS data |
| S20 | ASE and ASTS across tissues |
| S21 | Allele-specific analysis of gene expression and splicing |
| S22 | Allele-specific splicing analysis across human tissues |
| S23 | Selection of covariates by PCA of the gene expression matrix in each examined tissue |
| S24 | Selection of covariates by PCA of splicing matrix in each examined tissue |
| S25 | Selection of covariates by PCA of the transcript usage matrix in each examined tissue |
| S26 | Association of inferred factors with measured covariates |
| S27 | Consistency of sQTL identification across tissues |
| S28 | Classification of SV- and TR-associated eQTLs based on their representation in short-read datasets and linkage to nearby variants across tissues |
| S29 | Enrichment of sQTLs in genomic functional features |
| S30 | Correlation of effect size between eQTLs called from different pancreas tissue sites |
| S31 | Concordance between QTL effect sizes and allele-specific effects in matched tissues and genes |
| S32 | Correlation of eQTL effects between GTOP and GTEx in matched tissues and genes |
| S33 | A structural variant associated with IRGM expression |
| S35 | Assessment of eQTL sharing between GTOP and GTEx |
| S36 | Effects of allele frequency and sample size on eQTL portability between GTOP and GTEx |
| S37 | Proportion of fine-mapped 95% CSs of high-effect sQTLs with SV/TR as the lead variant |
| S38 | Enrichment of SVs or TRs in joint fine-mapping of regulatory variants after filtering loci with low coverage |
| S39 | SV/TR prioritization within mixed credible sets and enrichment analysis stratified by allele frequency and missingness |
| S40 | Multiple causal simulation and effect persistence after conditional analysis |
| S41 | Joint fine-mapping prioritizes an SV associated with NFATC1 expression |
| S42 | Heritability enrichment and GWAS colocalization across molecular phenotypes and tissues |
| S43 | Colocalization of cholelithiasis GWAS and TM4SF4 splicing QTL signals in the gallbladder |
| S44 | Sensitivity of colocalization results and characterization of GWAS loci with and without cis-eQTL colocalization. |
| S45 | Frequency-differentiated QTLs at disease-associated loci |

## Inputs and reproducibility

Processed figure inputs are stored in the corresponding `input/` directories. They include text tables, compressed tables, `.RDS` objects, and `.RData` objects.

```text
analysis_pipeline/
       ↓
processed analysis results
       ↓
figure-specific input/
       ↓
R plotting script
       ↓
manuscript figure
```

Most scripts can be run with:

```bash
Rscript Figure3.R
```

after adapting local paths and installing the packages required by the target script.

Common dependencies include `ggplot2`, `data.table`, `dplyr`, `tidyverse`, `ggpubr`, `patchwork`, `cowplot`, `ComplexHeatmap`, `locuszoomr`, `EnsDb.Hsapiens.v86`, `ggvenn`, `ggradar`, and `ggrastr`. Individual scripts may require additional packages.
