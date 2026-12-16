#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# SCRIPT: STAGE_0_prepare_assembly_by_bait_v2.sh
#
# GOAL
# ----
# Organize, for ONE bait at a time, a local structure like this:
#
#   YYYYYYY/
#   ├── ALL_SRAs_homo_YYYYYYY.list
#   ├── pramontar.list
#   ├── XXXXXXX/
#   │   ├── XXXXXXX.tsv
#   │   ├── XXXXXXX_YYYYYYY_hits_ids.txt
#   │   ├── XXXXXXX_YYYYYYY_hits_nt.fasta
#   │   ├── XXXXXXX__YYYYYYY.png
#   │   └── [files copied from the base assembly folder]
#   ├── XXXXXXX/
#   └── ...
#
# WHERE:
# ------
#   XXXXXXX = SRA accession, e.g.: SRR26641694
#   YYYYYYY = full bait name, e.g.: ACE2_Myotis_lucifugus_XP_023609437
#
# HOW IT WORKS
# ------------
# 1) You fill in BAIT_NAME in the CONFIG block.
# 2) The script replaces YYYYYYY with the bait's paths.
# 3) It reads/concatenates the lists of SRAs OK for assembly.
# 4) Generates the unique SRA list.
# 5) Creates one folder per SRA.
# 6) Copies the tBLASTn files into each SRA folder.
# 7) Looks for the matching plot in several possible directories.
# 8) Copies the base assembly files into each SRA folder.
#
# NOTE
# ----
# The script uses "YYYYYYY" and "XXXXXXX" as internal placeholders in the
# templates below. You only need to fill in BAIT_NAME once.
###############################################################################

###############################################################################
# MAIN CONFIGURATION — FILL IN HERE
###############################################################################

# Full bait name (YYYYYYY)
BAIT_NAME="ACE2_Myotis_lucifugus_XP_023609437"

# Base directory where the script will create the YYYYYYY folder.
# Default: current execution directory.
RUN_BASE_DIR="${PWD}"

# Folder whose files will be copied into EACH YYYYYYY/XXXXXXX/ folder
BASE_TEMPLATE_DIR="/home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/base"

# Directory where the bait's tBLASTn files are located.
# Here the script automatically swaps YYYYYYY for BAIT_NAME.
TBLASTN_DIR_TEMPLATES=(
  "/media/naiad/Vishnu/BLASTs_RUNs/Emballurinidae/tblastn_multi_isca/YYYYYYY"
)

###############################################################################
# PATHS OF THE SRA LISTS OK FOR ASSEMBLY
#
# Leave/edit these paths as needed.
# The script will replace YYYYYYY with the BAIT_NAME value.
###############################################################################
LIST_PATH_TEMPLATES=(
  "/media/naiad/Vishnu/BLASTs_RUNs/Emballurinidae/coverage_filter/YYYYYYY/good_sras_70pct.txt"
)

###############################################################################
# PLOT PATHS
#
# The script tries to find:
#   XXXXXXX__YYYYYYY.png
#
# It searches in the order below and copies the FIRST one it finds.
# I kept the third path exactly as you wrote it.
###############################################################################
PLOT_PATH_TEMPLATES=(
  "/media/naiad/Vishnu/BLASTs_RUNs/Emballurinidae/plots_querytrack_v3/YYYYYYY/XXXXXXX__YYYYYYY.png"
  )

###############################################################################
# DERIVED SETTINGS — NORMALLY NO NEED TO EDIT
###############################################################################
BAIT_DIR="${RUN_BASE_DIR}/${BAIT_NAME}"
ALL_SRA_LIST="${BAIT_DIR}/ALL_SRAs_homo_${BAIT_NAME}.list"
PRAMONTAR_LIST="${BAIT_DIR}/pramontar.list"

###############################################################################
# HELPER FUNCTIONS
###############################################################################

log() {
  echo "[$(date +'%F %T')] $*" >&2
}

warn() {
  echo "[$(date +'%F %T')] WARN: $*" >&2
}

die() {
  echo "[$(date +'%F %T')] ERROR: $*" >&2
  exit 1
}

# Replaces YYYYYYY with the bait name
replace_bait_placeholder() {
  local template="$1"
  printf '%s\n' "${template//YYYYYYY/${BAIT_NAME}}"
}

# Replaces YYYYYYY and XXXXXXX
replace_bait_and_sra_placeholders() {
  local template="$1"
  local sra="$2"
  local out="${template//YYYYYYY/${BAIT_NAME}}"
  out="${out//XXXXXXX/${sra}}"
  printf '%s\n' "${out}"
}

# Copies the file if it exists; if not, just warns
copy_if_exists() {
  local src="$1"
  local dst_dir="$2"

  if [[ -f "$src" ]]; then
    cp -f "$src" "$dst_dir/"
    log "Copied: $src  ->  $dst_dir/"
  else
    warn "File not found: $src"
  fi
}

###############################################################################
# STEP 1 — PREPARE THE BAIT BASE FOLDER
###############################################################################
prepare_bait_dir() {
  mkdir -p "$BAIT_DIR"
  log "Bait folder prepared: $BAIT_DIR"
}

###############################################################################
# STEP 2 — CONCATENATE LISTS AND GENERATE ALL_SRAs_homo_YYYYYYY.list
#
# The script:
# - reads all the existing lists
# - concatenates the content
# - extracts SRR/ERR/DRR-type tokens
# - removes duplicates
# - writes one accession per line
###############################################################################
build_all_sra_list() {
  local tmp_concat
  tmp_concat="$(mktemp)"
  trap 'rm -f "$tmp_concat"' RETURN

  : > "$tmp_concat"

  local found_any_list="no"
  local tpl resolved

  for tpl in "${LIST_PATH_TEMPLATES[@]}"; do
    resolved="$(replace_bait_placeholder "$tpl")"
    if [[ -f "$resolved" ]]; then
      log "Reading list: $resolved"
      cat "$resolved" >> "$tmp_concat"
      printf '\n' >> "$tmp_concat"
      found_any_list="yes"
    else
      warn "List not found: $resolved"
    fi
  done

  [[ "$found_any_list" == "yes" ]] || die "No SRA list was found."

  grep -Eo '([SED]RR[0-9]+)' "$tmp_concat" | sort -u > "$ALL_SRA_LIST"

  if [[ ! -s "$ALL_SRA_LIST" ]]; then
    die "The consolidated list ended up empty: $ALL_SRA_LIST"
  fi

  cp -f "$ALL_SRA_LIST" "$PRAMONTAR_LIST"

  local n
  n="$(wc -l < "$ALL_SRA_LIST" | tr -d ' ')"
  log "Consolidated list generated: $ALL_SRA_LIST"
  log "Copy generated: $PRAMONTAR_LIST"
  log "Total unique SRAs: $n"
}

###############################################################################
# STEP 3 — CREATE ONE SUBFOLDER PER SRA
#
# Structure created:
#   YYYYYYY/XXXXXXX/
###############################################################################
create_sra_subdirs() {
  local sra count=0

  while read -r sra; do
    [[ -z "$sra" ]] && continue
    mkdir -p "${BAIT_DIR}/${sra}"
    count=$((count + 1))
  done < "$ALL_SRA_LIST"

  log "Total SRA subfolders created: $count"
}

###############################################################################
# STEP 4 — COPY tBLASTn FILES INTO EACH SRA
#
# Source:
#   /media/.../tblastn_multi_isca/YYYYYYY/
#
# Expected files per SRA:
#   XXXXXXX.tsv
#   XXXXXXX_YYYYYYY_hits_ids.txt
#   XXXXXXX_YYYYYYY_hits_nt.fasta
###############################################################################
copy_tblastn_file_from_templates() {
  local filename="$1"
  local dst_dir="$2"
  local tpl resolved src found="no"

  for tpl in "${TBLASTN_DIR_TEMPLATES[@]}"; do
    resolved="$(replace_bait_placeholder "$tpl")"

    if [[ ! -d "$resolved" ]]; then
      continue
    fi

    src="${resolved}/${filename}"
    if [[ -f "$src" ]]; then
      cp -f "$src" "$dst_dir/"
      log "Copied tBLASTn: $src  ->  $dst_dir/"
      found="yes"
      break
    fi
  done

  if [[ "$found" == "no" ]]; then
    warn "tBLASTn file not found in any configured directory: ${filename}"
  fi
}

copy_tblastn_files_for_all_sras() {
  local tpl resolved existing_dirs=()

  for tpl in "${TBLASTN_DIR_TEMPLATES[@]}"; do
    resolved="$(replace_bait_placeholder "$tpl")"
    if [[ -d "$resolved" ]]; then
      existing_dirs+=("$resolved")
      log "tBLASTn directory available: $resolved"
    else
      warn "tBLASTn directory missing: $resolved"
    fi
  done

  (( ${#existing_dirs[@]} > 0 )) || die "No existing tBLASTn directory was found for bait ${BAIT_NAME}."

  local sra dst_dir
  while read -r sra; do
    [[ -z "$sra" ]] && continue
    dst_dir="${BAIT_DIR}/${sra}"

    copy_tblastn_file_from_templates "${sra}.tsv" "$dst_dir"
    copy_tblastn_file_from_templates "${sra}_${BAIT_NAME}_hits_ids.txt" "$dst_dir"
    copy_tblastn_file_from_templates "${sra}_${BAIT_NAME}_hits_nt.fasta" "$dst_dir"
  done < "$ALL_SRA_LIST"

  log "Copying of tBLASTn files complete."
}

###############################################################################
# STEP 5 — COPY PLOTS INTO EACH SRA
#
# The script looks for the PNG matching the SRA across several paths.
# It copies the FIRST file found.
###############################################################################
copy_plot_for_one_sra() {
  local sra="$1"
  local dst_dir="${BAIT_DIR}/${sra}"
  local tpl resolved found="no"

  for tpl in "${PLOT_PATH_TEMPLATES[@]}"; do
    resolved="$(replace_bait_and_sra_placeholders "$tpl" "$sra")"
    if [[ -f "$resolved" ]]; then
      cp -f "$resolved" "$dst_dir/"
      log "Plot copied: $resolved  ->  $dst_dir/"
      found="yes"
      break
    fi
  done

  if [[ "$found" == "no" ]]; then
    warn "No plot found for ${sra} (${BAIT_NAME})"
  fi
}

copy_plots_for_all_sras() {
  local sra
  while read -r sra; do
    [[ -z "$sra" ]] && continue
    copy_plot_for_one_sra "$sra"
  done < "$ALL_SRA_LIST"

  log "Plot search/copy complete."
}

###############################################################################
# STEP 6 — COPY THE BASE ASSEMBLY FILES INTO EACH SRA
#
# You mentioned "use cp *".
# Here I used:
#   cp -a "${BASE_TEMPLATE_DIR}/." DESTINATION/
#
# This is more robust than cp * because:
# - it copies everything from the base folder
# - it preserves structure/attributes
# - it doesn't fail due to bad shell expansion
###############################################################################
copy_base_template_to_all_sras() {
  [[ -d "$BASE_TEMPLATE_DIR" ]] || die "Base folder not found: $BASE_TEMPLATE_DIR"

  local sra dst_dir
  while read -r sra; do
    [[ -z "$sra" ]] && continue
    dst_dir="${BAIT_DIR}/${sra}"
    cp -a "${BASE_TEMPLATE_DIR}/." "$dst_dir/"
    log "Base files copied to: $dst_dir"
  done < "$ALL_SRA_LIST"

  log "Copying of base assembly files complete."
}

###############################################################################
# MAIN
###############################################################################
main() {
  log "=============================================================="
  log "Starting assembly preparation for bait: $BAIT_NAME"
  log "Execution base directory: $RUN_BASE_DIR"
  log "=============================================================="

  prepare_bait_dir
  build_all_sra_list
  create_sra_subdirs
  copy_tblastn_files_for_all_sras
  copy_plots_for_all_sras
  copy_base_template_to_all_sras

  log "=============================================================="
  log "DONE. Structure prepared at: $BAIT_DIR"
  log "=============================================================="
}

main "$@"
