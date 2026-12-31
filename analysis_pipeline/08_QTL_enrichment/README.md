# GTOP QTL Enrichment Analysis

This directory contains code for the enrichment analyses:

1. **Genomic annotation enrichment**: Bayesian enrichment analysis using [torus](https://github.com/xqwen/torus).
    
2. **S-LDSC enrichment analysis**: Stratified LD score regression for heritability enrichment using [LDSC](https://github.com/bulik/ldsc).
  

---

## Part 1: Genomic annotation enrichment

The `run_torus.sh` script performs Bayesian enrichment analysis using [torus](https://github.com/xqwen/torus). The pipeline consists of two main steps, each implemented as a function within the master script.


|Function|Description|
|---|---|
|`prepare`|Processes tensorQTL nominal results to generate torus input format.|
|`torus`|Executes torus in estimation mode (`-est`) to calculate enrichment parameters for each annotation category.|

---

## Part 2: S-LDSC enrichment analysis

### Annotation-specific enrichment

The `run_sldsc.sh` script uses stratified LD score regression (S-LDSC) to estimate the heritability enrichment of genomic annotations. It runs each annotation separately with baselineLD using [LDSC](https://github.com/bulik/ldsc).

| Function | Description |
| --- | --- |
| `generate_snp_f` | Generates three annotations: (1) significant QTL variants (`allsig`), (2) variants in SuSiE 95% credible sets with PIP > 0.01 (`finemap`), and (3) the same fine-mapped variants weighted by their maximum PIP among entries that pass both filters (`finemappip`). |
| `ldsc_annot_f` | Formats the SNP lists as chromosome-specific LDSC annotation files. |
| `make_annot_f` | Calculates LD scores for each annotation using `ldsc.py --l2`. |
| `enrichment_f` | Estimates heritability enrichment for each annotation using `ldsc.py --h2`. |

### Joint analysis of significant QTL variants

The `run_sldsc_joint.sh` script submits one S-LDSC model per tissue and GWAS trait. Each model includes the `allsig` annotations for **eQTL, sQTL, and tuQTL** as separate terms, with the single `base` annotation from baselineLD. Each QTL coefficient is estimated conditional on the other two QTL annotations and the base annotation.

| Command | Description |
| --- | --- |
| `make_base` | Extracts SNPs with a value of 1 in the base column of the baselineLD annotation files and submits SLURM jobs to calculate base LD scores for chromosomes 1–22 using the 1000 Genomes Phase 3 EAS reference panel. The jobs write the base reference to `input/base_snplist/ldscore/`. |
| `submit` | Uses the base reference and the precomputed `allsig` LD scores for the three QTL types to submit joint S-LDSC jobs with `ldsc.py --h2`. |

Run the commands from the analysis working directory. Update the `/PATH/TO/` paths in the script and place the chromosome-specific QTL annotation and LD score files under `input/paste_all_eas/{eQTL,sQTL,tuQTL}_allsig/`, with `<tissue>.` as the filename prefix.

```bash
bash run_sldsc_joint.sh make_base
# Wait for all 22 base LD-score jobs to finish before submitting.
bash run_sldsc_joint.sh submit
```

Joint regression results and LDSC logs are saved to `output/Rldsc_joint/<tissue>_allsig/` as `<trait>.results` and `<trait>.log`.

