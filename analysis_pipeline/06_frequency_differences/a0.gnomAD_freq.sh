
awk 'NR==FNR{a["chr"$1"_"$4"_"$6"_"$5]=$2;next}{OFS="\t";id=$1"_"$2"_"$4"_"$5;if(a[id]){$3=a[id];print $0}else if($1=="CHROM"){print $0}}' \
/path/to/data/genotype/gtop/gtop_snv.maf05.bim \
/path/to/data/gnomAD/gnomad_v4.1.afr_amr_eas_nfe_sas_AC_AN_AF.filtered.tsv \
> /path/to/data/genotype/gnomad/gtop_intersect_gnomad_info.txt
