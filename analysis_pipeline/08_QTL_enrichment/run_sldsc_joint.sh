#!/bin/bash

# Calculate the proportion of chip heritability attributable to QTL annotations
#
# Usage on the cluster:
#   bash run_sldsc.joint.sh make_base
#   bash run_sldsc.joint.sh submit
#
#
# The submit step runs one joint S-LDSC model for each trait/tissue/filetype:
#   base annotation + eQTL + juQTL + tuQTL


tissue_list=( Adipose Adrenal_Gland Gallbladder Liver Muscle Pancreas_Body Pancreas_Head Pancreas_Tail Skin Spleen Whole_Blood )
filetype_list=( allsig )

main(){
  action=${1:-help}
  if [ "${action}" = "make_base" ];then
    make_base_snplist_ldscore_f
  elif [ "${action}" = "submit" ];then
    partitioned_heritability_joint_rldsc_f
  else
    echo "Usage: bash $0 {make_base|submit}"
    echo "  make_base  make all-SNP/base annotation LD scores from a snplist"
    echo "  submit  submit joint S-LDSC jobs"
  fi
}

make_base_snplist_ldscore_f(){
path=`pwd`

mkdir -p ${path}/input/base_snplist

#snplist

for i in {1..22};do

zcat /PATH/TO/baselineLD.${i}.annot.gz|awk '{if($5==1) print $3}' >> ${path}/input/base_snplist/all_snp.snplist

done

base_snplist=${path}/input/base_snplist/all_snp.snplist

script=${path}/script/make_base_snplist_ldscore
annot=${path}/input/base_snplist/annot
result=${path}/input/base_snplist/ldscore
mkdir -p ${script} ${annot} ${result}

ldscpy=/PATH/TO/ldsc.py
geno=/PATH/TO/1000G_Phase3_EAS_plinkfiles
weights=/PATH/TO/1000G_Phase3_EAS_weights_hm3_no_MHC

if [ ! -f ${base_snplist} ];then
  echo "Cannot find base snplist: ${base_snplist}"
  echo "Please put your snplist there, or edit base_snplist in this function."
  exit 1
fi

for chr in $(seq 1 22)
do
echo '
library(data.table)

snplist <- fread("'${base_snplist}'", header=FALSE, stringsAsFactors=FALSE, data.table=FALSE)
snps <- unique(snplist[, 1])

bim <- fread("'${geno}'/1000G.EAS.QC.'${chr}'.bim",
             header=FALSE, stringsAsFactors=FALSE, data.table=FALSE)

bim$base <- 0
bim$base[match(snps, bim$V2, nomatch=0)] <- 1

annot <- bim[, c(1, 4, 2, 3, 7)]
colnames(annot) <- c("CHR", "BP", "SNP", "CM", "base")

write.table(annot[, 5],
            "'${annot}'/base.'${chr}'.annot",
            row.names=FALSE, col.names=TRUE, quote=FALSE, sep="\t")
' > ${script}/base.${chr}.r

echo '#!/bin/bash
#SBATCH --job-name=base.'${chr}'.ldscore
#SBATCH --partition=cu-1,cu-short,cpuPartition
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --error=base.'${chr}'.err
#SBATCH --output=base.'${chr}'.out
##########################################

echo "process will start at : "
date
echo "++++++++++++++++++++++++++++++++++++++++"

module load R/3.6.2-anaconda3
cd '${script}'
R CMD BATCH --no-save '${script}'/base.'${chr}'.r
module unload R/3.6.2-anaconda3

source /PATH/TO/conda.sh
conda activate ldsc_env
gzip -c '${annot}'/base.'${chr}'.annot > '${result}'/base.'${chr}'.annot.gz

'${ldscpy}' \
  --l2 \
  --bfile '${geno}'/1000G.EAS.QC.'${chr}' \
  --ld-wind-cm 1 \
  --annot '${result}'/base.'${chr}'.annot.gz \
  --thin-annot \
  --out '${result}'/base.'${chr}' \
  --print-snps '${weights}'/weights.EAS.hm3_noMHC.list

conda deactivate

wait
echo "process end at : "
date
wait' > ${script}/base.${chr}.sh

  cd ${script}
  sbatch ${script}/base.${chr}.sh
  echo "base chr${chr} is submitted"

  process=`squeue | wc -l`
  while (( process >= 500 ))
  do
    echo "Current number of jobs is larger than 500"
    echo "Wait another 10 seconds"
    sleep 10
    process=`squeue | wc -l`
  done
done
}

partitioned_heritability_joint_rldsc_f(){
path=`pwd`

# hg19 EAS reference files, kept consistent with run.ldsc.addfinemap.split.tissue.sh.
plink_file=/PATH/TO/1000G_Phase3_EAS_plinkfiles
weights=/PATH/TO/1000G_Phase3_EAS_weights_hm3_no_MHC

# Base annotation LD score made by:
#   bash run_sldsc.joint.sh make_base
base=${path}/input/base_snplist/ldscore

ldscpy=/PATH/TO/ldsc.py
update=/PATH/TO/GWAS_sumstatsdir/

for tissue in ${tissue_list[@]}
do
  for file_t in ${filetype_list[@]}
  do
    script=${path}/script/SLDSC_Rldsc_joint/${tissue}_${file_t}
    result=${path}/output/Rldsc_joint/${tissue}_${file_t}
    mkdir -p ${script} ${result}

    eqtl=${path}/input/paste_all_eas/eQTL_${file_t}/${tissue}.
    sqtl=${path}/input/paste_all_eas/sQTL_${file_t}/${tissue}.
    tuqtl=${path}/input/paste_all_eas/tuQTL_${file_t}/${tissue}.

    for file in ${update}/*.sumstats.gz
    do
      tissueName=`echo "$file" |awk -F"/" '{print $NF;exit}'|awk -F".sumstats.gz" '{print $1;exit}'`

      if [ -f ${result}/${tissueName}.results ] && [ -f ${result}/${tissueName}.log ];then
        echo "${tissue} ${file_t} ${tissueName} already exists, skip"
        continue
      fi

echo '#!/bin/bash
#SBATCH --job-name=rldsc.'${tissue}'.'${file_t}'.'${tissueName}'
#SBATCH --partition=cu-1,cu-short,cpuPartition
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=2
#SBATCH --error='${tissueName}'.err
#SBATCH --output='${tissueName}'.out
##########################################

echo "process will start at : "
date
echo "++++++++++++++++++++++++++++++++++++++++"

source /PATH/TO/conda.sh
conda activate ldsc_env

'${ldscpy}' \
  --h2 '${update}'/'${tissueName}'.sumstats.gz \
  --ref-ld-chr '${base}'/base.,'${eqtl}','${sqtl}','${tuqtl}' \
  --w-ld-chr '${weights}'/weights.EAS.hm3_noMHC. \
  --overlap-annot \
  --print-coefficients \
  --frqfile-chr '${plink_file}'/1000G.EAS.QC. \
  --out '${result}'/'${tissueName}' \
  --print-delete-vals

conda deactivate

wait
echo "processs will sleep 30s"
sleep 5
echo "process end at : "
date
wait' > ${script}/${tissueName}.sh

      cd ${script}
      sbatch ${script}/${tissueName}.sh
      echo "${tissue} ${file_t} ${tissueName} is submitted"

      process=`squeue | wc -l`
      while (( process >= 500 ))
      do
        echo "Current number of jobs is larger than 500"
        echo "Wait another 10 seconds"
        sleep 10
        process=`squeue | wc -l`
      done
    done
  done
done
}

main "$@"
