#!/bin/bash
set -euo pipefail

# ============================== settings ==============================

ROOT=/virtual/project/fine-mapping
BAM_LIST=/virtual/data/LRS_WGS_bam.list
DEPTH_DIR=${ROOT}/01_low_coverage_stat/per-base
OUT_DIR=${ROOT}/02_poor_coverage_filter
REGION_DIR=${ROOT}/03_region_bed
FINE_MAP_ROOT=${ROOT}/output
LD_BLOCK_R=/virtual/scripts/define_LD_block_QTL.R
RSCRIPT=/virtual/software/Rscript

MOSDEPTH=/virtual/software/mosdepth
BEDTOOLS=/virtual/software/bedtools
THREADS=4
DEPTH=5
SAMPLE_FRAC=0.85
BASE_FRAC=0.995
BATCH_SIZE=5000

# eGene BED and ±1 Mb BED; format: chr  start  end  gene_id
EGENE_BED=${REGION_DIR}/eGene.bed
EGENE_1M_BED=${REGION_DIR}/eGene.1M.bed

mkdir -p "$DEPTH_DIR" "$OUT_DIR" "$REGION_DIR"

# ============================== function ==============================
function log(){
    echo "[$(date '+%F %T')] $*"
}

function bedtools(){
    "$BEDTOOLS" "$@"
}

function check_tools(){
    command -v awk >/dev/null || { echo "awk not found" >&2; exit 1; }
    [[ -x "$BEDTOOLS" ]] || { echo "bedtools not found: $BEDTOOLS" >&2; exit 1; }
    [[ -x "$MOSDEPTH" ]] || { echo "mosdepth not found: $MOSDEPTH" >&2; exit 1; }
    [[ -x "$RSCRIPT" ]] || { echo "Rscript not found: $RSCRIPT" >&2; exit 1; }
}

function coverage_threshold(){
    local n
    n=$(find "$DEPTH_DIR" -maxdepth 1 -type f -name '*.per-base.bed.gz' | wc -l)
    [[ "$n" -gt 0 ]] || { echo "No *.per-base.bed.gz under $DEPTH_DIR" >&2; return 1; }

    MIN_SAMPLE=$(awk -v n="$n" -v f="$SAMPLE_FRAC" 'BEGIN{
        x=n*f; print (x==int(x)) ? int(x) : int(x)+1
    }')

    log "samples=$n require>=${MIN_SAMPLE} samples for base passing"
}

# ============================== Step 1: mosdepth ==============================
function mosdepth_genome(){
    log "Step 1: calculate genome-level per-base depth"
    check_tools
    [[ -s "$BAM_LIST" ]] || { echo "BAM list not found: $BAM_LIST" >&2; exit 1; }

    mkdir -p "$DEPTH_DIR"

    while IFS=$'\t' read -r bam extra; do
        [[ -n "$bam" ]] || continue
        [[ -s "$bam" ]] || { echo "BAM not found: $bam" >&2; continue; }

        sample=$(basename "$bam")
        sample=${sample%%.*}

        log "Running mosdepth: $sample"
        "$MOSDEPTH" -t "$THREADS" "$DEPTH_DIR/$sample" "$bam"
    done < "$BAM_LIST"

    coverage_threshold
}

# ============================== Step 2: region depth core function ==============================
# Input: region BED, work directory prefix, and output filename
function region_depth_qc(){
    local region_bed=$1
    local work_root=$2
    local result_file=$3

    [[ -s "$region_bed" ]] || { echo "Region BED not found: $region_bed" >&2; return 1; }

    coverage_threshold
    mkdir -p "$work_root"

    local i=0
    local bam_depth
    local pass_bed="$work_root/pass.base.bed"

    rm -rf "$work_root/sample-pass"
    mkdir -p "$work_root/sample-pass"

    # Keep bases with depth > DEPTH that fall within the target region for each sample
    while IFS= read -r bam_depth; do
        i=$((i+1))
        bedtools intersect -a "$bam_depth" -b "$region_bed" -wa |
            awk -v d="$DEPTH" 'BEGIN{OFS="\t"} $4>=d{print $1,$2,$3}' \
            > "$work_root/sample-pass/s${i}.bed"
    done < <(find "$DEPTH_DIR" -maxdepth 1 -type f -name '*.per-base.bed.gz' | sort)

    shopt -s nullglob
    local pass_files=("$work_root"/sample-pass/s*.bed)
    shopt -u nullglob
    [[ ${#pass_files[@]} -gt 0 ]] || { echo "No sample PASS BEDs" >&2; return 1; }

    # Keep base intervals covered by at least MIN_SAMPLE samples
    bedtools multiinter -i "${pass_files[@]}" |
        awk -v n="$MIN_SAMPLE" 'BEGIN{OFS="\t"} $4>=n{print $1,$2,$3}' |
        bedtools sort |
        bedtools merge > "$pass_bed"

    # Summarize covered bases and coverage proportion by region gene_id
    bedtools intersect \
    -a "$region_bed" \
    -b "$pass_bed" \
    -wao |
    awk -v f="0.995" -v OFS="\t" '
    {
        g=$4
        total[g]=$3-$2
        if($NF>0) pass[g]+=$NF
    }
    END{
        for(g in total){
            cov=(pass[g]+0)/total[g]
            print g,total[g],pass[g]+0,cov,(cov>f)
        }
    }'  | sort -k1,1 |
        awk 'BEGIN{OFS="\t"; print "gene_id", "total_bp", "pass_bp", "coverage", "pass"}
             {print}' > "$result_file"

    rm -rf "$work_root/sample-pass"
}

# ============================== Step 2: eGene region ==============================
function egene_depth(){
    log "Step 2: calculate depth in eGene regions"
    region_depth_qc "$EGENE_BED" "$OUT_DIR/egene/tmp" \
        "$OUT_DIR/egene/LRS_gene_depth_QC.tsv"
}

# ============================== Step 3: eGene ±1 Mb region ==============================
function egene_1m_depth(){
    log "Step 3: calculate depth in eGene +/-1 Mb regions"
    region_depth_qc "$EGENE_1M_BED" "$OUT_DIR/egene_1m/tmp" \
        "$OUT_DIR/egene_1m/LRS_gene_1M_depth_QC.tsv"
}

# ============================== Step 4: define fine-mapping LD blocks ==============================
function define_ld_blocks(){
    log "Step 4: define fine-mapping LD and credible-set blocks"

    [[ -s "$LD_BLOCK_R" ]] || { echo "LD block R script not found: $LD_BLOCK_R" >&2; return 1; }
    [[ -x "$RSCRIPT" ]] || { echo "Rscript not found: $RSCRIPT" >&2; return 1; }

    local gene_file="$OUT_DIR/egene/LRS_gene_depth_QC.tsv"
    local region_file="$OUT_DIR/egene_1m/LRS_gene_1M_depth_QC.tsv"
    local coverage_file="$OUT_DIR/fine_mapping_ld/egene_coverage_for_ld.tsv"

    [[ -s "$gene_file" ]] || { echo "eGene coverage not found: $gene_file" >&2; return 1; }
    [[ -s "$region_file" ]] || { echo "eGene 1M coverage not found: $region_file" >&2; return 1; }

    mkdir -p "$(dirname "$coverage_file")"
    awk -F '\t' -v OFS='\t' '
        NR == 1 { next }
        FNR == NR { region[$1]=$4; next }
        FNR == 1 { print "gene_id", "Region_coverage", "Gene_coverage"; next }
        { print $1, region[$1], $4 }
    ' "$region_file" "$gene_file" > "$coverage_file"

    "$RSCRIPT" "$LD_BLOCK_R" \
        --root "$ROOT" \
        --snp-pvar "$ROOT/input/plink_tmp/snp.pvar" \
        --coverage "$coverage_file" \
        --fine-map-res "$ROOT/input/Fine_mapping_res" \
        --gene-info "$ROOT/input/GTOP_gencode_v47.gene_info.txt" \
        --out-dir "$FINE_MAP_ROOT" \
        --plink-tmp "$ROOT/input/plink_tmp" \
        --rds-dir "$ROOT/input/plink_tmp/chr_rds"
}

# ============================== Step 5: fine-mapping high-LD region ==============================
function fine_mapping_ld_depth(){
    log "Step 5: calculate depth in fine-mapping high-LD regions"

    local family types ld_blocks gene_suffix out_root in_file out_file

    for family in eQTL juQTL tuQTL; do
        case "$family" in
            eQTL) gene_suffix=eGene ;;
            juQTL) gene_suffix=juGene ;;
            tuQTL) gene_suffix=tuGene ;;
        esac

        case "$family" in
            eQTL)
                types=(Joint_Fine_mapping SNV_Fine_mapping SV_Fine_mapping TR_Fine_mapping)
                ;;
            juQTL)
                types=(Joint_Fine_mapping SNV_Fine_mapping SV_Fine_mapping TR_Fine_mapping)
                ;;
            tuQTL)
                types=(Joint_Fine_mapping SNV_Fine_mapping SV_Fine_mapping TR_Fine_mapping)
                ;;
        esac

        ld_blocks=(causal_variant_within_medianPurity CS)
        out_root="$OUT_DIR/fine_mapping_ld/$family"
        mkdir -p "$out_root/tmp"

        for type in "${types[@]}"; do
            for ld_block in "${ld_blocks[@]}"; do
                if [[ "$family" == "eQTL" ]]; then
                    in_file="${FINE_MAP_ROOT}/${type}/LRS_DP5_poor_coverage_fine_mapp_${gene_suffix}.${ld_block}.block.sorted.bed"
                else
                    in_file="${FINE_MAP_ROOT}/${family}/${type}/LRS_DP5_poor_coverage_fine_mapp_${gene_suffix}.${ld_block}.block.sorted.bed"
                fi
                out_file="$out_root/${family}.${type}.${ld_block}.QC.tsv"

                if [[ -s "$in_file" ]]; then
                    region_depth_qc "$in_file" "$out_root/tmp/${type}.${ld_block}" "$out_file"
                else
                    log "SKIP missing input: $in_file"
                fi
            done
        done
    done
}

# ============================== Main workflow ==============================
function usage(){
    echo "Usage: $0 {mosdepth_genome|egene|egene_1m|ld_blocks|fine_mapping_ld|all}"
}

function main(){
    local stage=${1:-all}

    case "$stage" in
        mosdepth_genome) mosdepth_genome ;;
        egene) egene_depth ;;
        egene_1m) egene_1m_depth ;;
        ld_blocks) define_ld_blocks ;;
        fine_mapping_ld) fine_mapping_ld_depth ;;
        all)
            mosdepth_genome
            egene_depth
            egene_1m_depth
            define_ld_blocks
            fine_mapping_ld_depth
            ;;
        *) usage; exit 2 ;;
    esac
}

main "$@"
