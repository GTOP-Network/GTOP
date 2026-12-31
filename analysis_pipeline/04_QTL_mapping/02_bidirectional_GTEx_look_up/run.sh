#!/usr/bin/env bash
# LD -> nominal extraction -> reciprocal matching. No plotting.
set -euo pipefail

pipeline_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
stage="${1:-all}"

usage() {
  cat <<'EOF'
Usage: bash run.sh [all|ld|extract|match]
  all      LD, nominal extraction, then both lookup directions (default)
  ld       GTEx leads in EAS LD; GTOP leads in EUR LD
  extract  Extract target nominal data using the original shell commands
  match    Reuse existing LD/nominal files; run both matching scripts

Copy config.example.sh to config.sh and supply your own paths first.
QTL_CONFIG: optional absolute path to a different config file.
QTL_WORKDIR: your working directory, configured in config.sh.
RSCRIPT: your Rscript executable/path, configured in config.sh.
Existing complete LD results and nominal files are reused.
Existing matching tables are protected against overwriting.
EOF
}

case "$stage" in
  -h|--help|help) usage; exit 0 ;;
  all|ld|extract|match) ;;
  *) usage >&2; exit 2 ;;
esac
[[ $# -le 1 ]] || { usage >&2; exit 2; }

fail() { echo "ERROR: $*" >&2; exit 1; }
require_file() { [[ -s "$1" ]] || fail "Missing or empty file: $1"; }

config_file="${QTL_CONFIG:-$pipeline_dir/config.sh}"
if [[ -f "$config_file" ]]; then
  # User-owned shell configuration; all settings are exported to child scripts.
  source "$config_file"
else
  fail "Configuration not found: $config_file. Copy config.example.sh to config.sh and provide your own paths."
fi
rscript="${RSCRIPT:-Rscript}"

require_setting() {
  local name="$1" value="${!1:-}"
  [[ -n "$value" && "$value" != /path/to/* ]] || fail "Set $name to your own path in $config_file."
  [[ "$value" == /* ]] || fail "$name must be an absolute path."
}

if [[ "$stage" != extract ]]; then
  command -v "$rscript" >/dev/null 2>&1 || fail "Rscript not found: $rscript (set RSCRIPT)."
fi



require_setting QTL_WORKDIR
[[ -d "$QTL_WORKDIR" ]] || fail "Working directory does not exist: $QTL_WORKDIR"
cd "$QTL_WORKDIR"

eas_ld=output/GTEx_leadvariant_output_ld_1000G_EAS
eur_ld=output/GTOP_leadvariant_output_ld_1000G_EUR

protect_matching_tables() {
  local d f
  for d in fig_GTExLead_in_GTOP fig_GTOPLead_in_GTEx; do
    for f in "$d"/*.txt; do
      [[ ! -e "$f" ]] || fail "Existing result preserved: $f. Use a separate QTL_WORKDIR for a new run"
    done
  done
}

valid_ld_status() {
  [[ -s "$1/plink_status.tsv" ]] &&
    awk -F '\t' 'NR > 1 {n++; if ($2 != "done") bad=1} END {exit !(n > 0 && !bad)}' "$1/plink_status.tsv"
}

ld_ready() {
  [[ -s "$1/all_chr.signed_r.ld.tsv.gz" && -s "$2" ]] && valid_ld_status "$1"
}

check_ld_destination() {
  local d="$1" metadata="$2"
  if ld_ready "$d" "$metadata"; then return; fi
  if [[ -e "$metadata" ]] || [[ -d "$d" && -n "$(ls -A "$d")" ]]; then
    fail "Incomplete/pre-existing LD output preserved: $d or $metadata. Use a separate QTL_WORKDIR to rerun LD, or match to reuse an existing LD table."
  fi
}

run_ld_one() {
  local script="$1" d="$2" metadata="$3"
  if ld_ready "$d" "$metadata"; then
    echo "Reusing LD: $d/all_chr.signed_r.ld.tsv.gz"
    return
  fi
  "$rscript" "$pipeline_dir/bin/$script"
  require_file "$d/all_chr.signed_r.ld.tsv.gz"
  require_file "$metadata"
  valid_ld_status "$d" || fail "Some PLINK jobs failed; inspect $d/plink_status.tsv."
}

run_ld() {
  local name executable
  for name in GTEX_EGENE_DIR GTOP_PERM_DIR GTOP_PVAR_FILE EAS_REF_PREFIX EUR_REF_PREFIX; do
    require_setting "$name"
  done
  for name in PLINK_EAS PLINK_EUR; do
    executable="${!name:-}"
    [[ -n "$executable" ]] && command -v "$executable" >/dev/null 2>&1 || fail "Set $name to your installed PLINK executable in $config_file."
  done
  check_ld_destination "$eas_ld" output/gtex.eqtl.leadvariant.txt
  check_ld_destination "$eur_ld" output/gtop.eqtl.leadvariant.txt
  run_ld_one run_ld_1000g_parallel.GTEx.R "$eas_ld" output/gtex.eqtl.leadvariant.txt
  run_ld_one run_ld_1000g_parallel.GTOP.R "$eur_ld" output/gtop.eqtl.leadvariant.txt
}

run_extract() {
  local name
  for name in TISSUE_INFO_FILE GTOP_PERM_DIR GTEX_NOMINAL_DIR GTOP_NOMINAL_DIR; do
    require_setting "$name"
  done
  require_file "$TISSUE_INFO_FILE"
  command -v pigz >/dev/null 2>&1 || fail "pigz not found."
  require_file output/gtex.eqtl.leadvariant.txt
  bash "$pipeline_dir/bin/extract_nominal.sh"
}

run_match() {
  local name
  for name in TISSUE_INFO_FILE GTEX_EGENE_DIR GTOP_PERM_DIR GTOP_PVAR_FILE GTOP_VCF_FILE GTEX_HEADER_FILE GTOP_HEADER_FILE EAS_REF_PREFIX; do
    require_setting "$name"
  done
  require_file "$eas_ld/all_chr.signed_r.ld.tsv.gz"
  require_file "$eur_ld/all_chr.signed_r.ld.tsv.gz"
  "$rscript" "$pipeline_dir/bin/run_match.gtexlead.gtop.R"
  compgen -G 'fig_GTExLead_in_GTOP/*.GTExLead.in_GTOP.slope.with_proxy.allele_harmonized.txt' >/dev/null || fail "No GTEx-to-GTOP tissue tables generated; check missing-input warnings."
  "$rscript" "$pipeline_dir/bin/run_match.gtoplead.gtex.R"
  compgen -G 'fig_GTOPLead_in_GTEx/*.leadqtl.slope.plot.with_proxy.allele_harmonized.txt' >/dev/null || fail "No GTOP-to-GTEx tissue tables generated; check missing-input warnings."
}

case "$stage" in
  all) protect_matching_tables; run_ld; run_extract; run_match ;;
  ld) run_ld ;;
  extract) run_extract ;;
  match) protect_matching_tables; run_match ;;
esac
echo "Completed stage: $stage"
