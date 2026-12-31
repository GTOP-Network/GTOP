#!/usr/bin/env bash
# Original nominal extraction commands from ../00.run.sh.
# No changes to gene selection, grep matching, column numbers or filenames.
set -e
workpath="${QTL_WORKDIR:?Set QTL_WORKDIR in config.sh and run via 00.run.sh}"
cd "$workpath"
gtex_nominal="${GTEX_NOMINAL_DIR:?Provide your own GTEX_NOMINAL_DIR in config.sh}"
gtop_nominal="${GTOP_NOMINAL_DIR:?Provide your own GTOP_NOMINAL_DIR in config.sh}"
[[ -s ./output/gtex.eqtl.leadvariant.txt ]] || {
  echo "Missing output/gtex.eqtl.leadvariant.txt; run the LD stage first." >&2
  exit 1
}
pick_eQTL(){

our_eGene=$workpath/output/GTOP/eGene
our_eGene_gtex_nominal=$workpath/output/GTOP_discovery/GTEx_nominal
eGene_gtex_nominal=$workpath/output/GTEx_discovery/GTOP_nominal

# mkdir -p $eGene
mkdir -p "$our_eGene_gtex_nominal" "$our_eGene" "$eGene_gtex_nominal"


	cat "$TISSUE_INFO_FILE" | while read ourid gtexid;do
	echo $gtexid $ourid

if [ ! -f "$GTOP_PERM_DIR/$ourid.perm.cis_qtl.txt.gz" ];then
echo "skip"
continue
fi

if [ ! -f "$our_eGene_gtex_nominal/$ourid.$gtexid.txt.gz" ];then
	pigz -dc "$GTOP_PERM_DIR/$ourid.perm.cis_qtl.txt.gz"|awk '{if(NR > 1 && $18 < 0.05) print $1}'|awk -F"." '{print $1}' > "$our_eGene/$ourid.eGenelist"

	pigz -dc "$gtex_nominal/$gtexid.allpairs_addrsid.txt.gz" |grep -F -f "$our_eGene/$ourid.eGenelist"|pigz -c > "$our_eGene_gtex_nominal/$ourid.$gtexid.txt.gz"
fi

	# GTEx eGene in GTOP nominal
	if [ ! -f "$eGene_gtex_nominal/$ourid.$gtexid.txt.gz" ];then
	pigz -dc "$gtop_nominal/$ourid.cis_eQTL.all_pairs.txt.gz" |grep -F -f <(cat ./output/gtex.eqtl.leadvariant.txt|grep "$gtexid"|awk '{print $5}')|pigz -c > "$eGene_gtex_nominal/$ourid.$gtexid.txt.gz"
	fi

	done

}

pick_eQTL
