#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# BRIAREUS — RECOVERY Orchestrator (without touching the old scripts)
#
# What it does:
#  1) Discovers ISCA_FASTA / OUT_BASE / LOG_DIR / SSD_BASE from the MINI script.
#  2) Phase rule (conversion vs BLAST):
#     - If the log does NOT show the start of BLAST, cleans up partial artifacts
#       for the SRR (work_SRR*, partial FASTQ) to start fresh.
#     - If the log shows the start of BLAST, assumes FASTQ/DB were already created.
#  3) Uses the logs to "seal" NO_HITS cases (empty TSV) with a sentinel line.
#  4) Recomputes pendentes.txt based on missing TSVs (per bait).
#  5) Optional: removes orphan workdirs and orphan fasterq.tmp.* (safely).
#  6) Runs the normal bria_orchestrator.sh.
###############################################################################

# --- Minimal settings (adjust if you want) ---
MINI_SCRIPT="./run_tblastn_multibait_mini.sh"
ORQ="./bria_orchestrator.sh"

PENDENTES="pendentes.txt"
BACKUP_DIR="_recovery_backups"
RECOVERY_TAG="#NO_HITS"

# Clean up orphan workdirs? (1 = yes; 0 = no)
CLEAN_ORPHAN_WORKDIRS=1

# Clean up orphan fasterq.tmp.* in SSD_BASE? (1 = yes; 0 = no)
# Safety: only cleans up if there is NO fasterq-dump currently running.
CLEAN_FASTERQ_TMP=1

# If you want to run only the "fix state / rebuild pending" step without running the orchestrator:
DRY_RUN=0

###############################################################################
# Helpers
###############################################################################

die() { echo "[RECOVERY][ERROR] $*" >&2; exit 1; }

extract_var_from_script() {
  local script="$1"
  local var="$2"
  local line
  line="$(grep -E "^[[:space:]]*${var}=" "$script" | head -n 1 || true)"
  [[ -n "$line" ]] || return 1
  echo "$line" | sed -E "s/^[[:space:]]*${var}=//" | sed -E "s/^['\"]//; s/['\"][[:space:]]*$//"
}

list_iscas() {
  local fasta="$1"
  grep "^>" "$fasta" | sed 's/^>//' | awk '{print $1}'
}

log_says_no_hits_for_isca() {
  local logfile="$1"
  local sra="$2"
  local isca="$3"
  grep -Fq "[$sra][$isca] tblastn completed, but the TSV is empty (no hits)." "$logfile" 2>/dev/null
}

seal_no_hits_tsv() {
  local tsv="$1"
  local sra="$2"
  local isca="$3"
  printf "%s\t%s\t%s\n" "$RECOVERY_TAG" "$sra" "$isca" > "$tsv"
}

is_tsv_effectively_done() {
  local tsv="$1"
  [[ -f "$tsv" ]]
}

blast_started_in_log() {
  local logfile="$1"
  # Strong evidence that BLAST phase has already started.
  #  - "Running tblastn..."
  #  - "Output already exists and is not empty. Skipping."
  grep -Eq "\] (Running tblastn\.\.\.|Output already exists and is not empty\. Skipping\.)" "$logfile" 2>/dev/null
}

safe_rm() {
  # rm with minimal protection against an empty variable
  local target="$1"
  [[ -n "$target" ]] || return 0
  rm -rf -- "$target" 2>/dev/null || true
}

clean_partial_for_srr() {
  local sra="$1"
  local ssd_base="$2"

  # typical workdir
  local workdir="$ssd_base/work_${sra}"

  # typical FASTQs (single-end and paired-end)
  local f1="$ssd_base/${sra}.fastq"
  local f2="$ssd_base/${sra}_1.fastq"
  local f3="$ssd_base/${sra}_2.fastq"

  safe_rm "$workdir"
  safe_rm "$f1"
  safe_rm "$f2"
  safe_rm "$f3"
}

clean_orphan_fasterq_tmp() {
  local ssd_base="$1"

  # do not touch anything if fasterq-dump is currently running
  if pgrep -x fasterq-dump >/dev/null 2>&1; then
    echo "[RECOVERY] fasterq-dump is running -> will NOT clean up fasterq.tmp.* now."
    return 0
  fi

  shopt -s nullglob
  local tmps=("$ssd_base"/fasterq.tmp.*)
  shopt -u nullglob

  if [[ ${#tmps[@]} -eq 0 ]]; then
    return 0
  fi

  echo "[RECOVERY] Cleaning up orphan fasterq.tmp.* dirs in SSD_BASE (${#tmps[@]} found)..."
  for d in "${tmps[@]}"; do
    safe_rm "$d"
  done
}

###############################################################################
# Main
###############################################################################

[[ -f "$MINI_SCRIPT" ]] || die "Could not find $MINI_SCRIPT (run this from the scripts folder)."
[[ -f "$ORQ" ]] || die "Could not find $ORQ (bria_orchestrator.sh)."
[[ -f "$PENDENTES" ]] || die "Could not find $PENDENTES."

ISCA_FASTA="$(extract_var_from_script "$MINI_SCRIPT" "ISCA_FASTA" || true)"
OUT_BASE="$(extract_var_from_script "$MINI_SCRIPT" "OUT_BASE" || true)"
LOG_DIR="$(extract_var_from_script "$MINI_SCRIPT" "LOG_DIR" || true)"
SSD_BASE="$(extract_var_from_script "$MINI_SCRIPT" "SSD_BASE" || true)"

[[ -n "$ISCA_FASTA" && -f "$ISCA_FASTA" ]] || die "Failed to discover ISCA_FASTA from the MINI script, or the file does not exist."
[[ -n "$OUT_BASE" ]] || die "Failed to discover OUT_BASE from the MINI script."
[[ -n "$LOG_DIR" ]] || die "Failed to discover LOG_DIR from the MINI script."
[[ -n "$SSD_BASE" ]] || die "Failed to discover SSD_BASE from the MINI script."

# ---- Resolve chained variables ($SSD_BASE, $OUT_BASE) ----
OUT_BASE="${OUT_BASE//\$SSD_BASE/$SSD_BASE}"
LOG_DIR="${LOG_DIR//\$SSD_BASE/$SSD_BASE}"
LOG_DIR="${LOG_DIR//\$OUT_BASE/$OUT_BASE}"

# Normalize trailing slashes
SSD_BASE="${SSD_BASE%/}"
OUT_BASE="${OUT_BASE%/}"
LOG_DIR="${LOG_DIR%/}"

OUT_BASE="${OUT_BASE//\/\//\/}"
LOG_DIR="${LOG_DIR//\/\//\/}"


mkdir -p "$BACKUP_DIR"

echo "==============================================="
echo "[RECOVERY] ISCA_FASTA: $ISCA_FASTA"
echo "[RECOVERY] OUT_BASE:   $OUT_BASE"
echo "[RECOVERY] LOG_DIR:    $LOG_DIR"
echo "[RECOVERY] SSD_BASE:   $SSD_BASE"
echo "[RECOVERY] Pending:    $PENDENTES"
echo "==============================================="

# Backup of pendentes
TS="$(date +%Y%m%d_%H%M%S)"
cp -p "$PENDENTES" "$BACKUP_DIR/pendentes.txt.bak_$TS"

# List of baits
mapfile -t ISCAS < <(list_iscas "$ISCA_FASTA")
[[ "${#ISCAS[@]}" -gt 0 ]] || die "No bait found in $ISCA_FASTA"

# Recompute pending list (new temporary file)
NEW_PENDENTES="$BACKUP_DIR/pendentes.recovery_$TS.txt"
: > "$NEW_PENDENTES"

# For the report
REPORT="$BACKUP_DIR/report.recovery_$TS.txt"
: > "$REPORT"

# Iterate over currently pending SRRs
while read -r SRA; do
  [[ -z "$SRA" ]] && continue
  [[ "$SRA" =~ ^# ]] && continue

  local_log="$LOG_DIR/${SRA}.log"

  # 0) Phase rule: if BLAST hasn't started, we clean up partial artifacts
  #    to guarantee a clean restart (without inheriting a truncated FASTQ).
  blast_started=0
  if [[ -f "$local_log" ]] && blast_started_in_log "$local_log"; then
    blast_started=1
  fi

  if [[ "$blast_started" -eq 0 ]]; then
    # Only clean up if there is any sign of a previous attempt (log exists, or workdir exists, or fastq exists)
    if [[ -f "$local_log" || -d "$SSD_BASE/work_${SRA}" || -f "$SSD_BASE/${SRA}.fastq" || -f "$SSD_BASE/${SRA}_1.fastq" || -f "$SSD_BASE/${SRA}_2.fastq" ]]; then
      clean_partial_for_srr "$SRA" "$SSD_BASE"
      echo "[CLEAN] $SRA (BLAST hadn't started -> cleaned up work_SRR and partial FASTQs)" >> "$REPORT"
    fi
  fi

  # 1) State of the SRA: only assumed complete if ALL baits have a non-empty TSV
  all_done=1
  sealed_count=0
  missing_count=0

  for ISCA in "${ISCAS[@]}"; do
    out_dir="$OUT_BASE/$ISCA"
    tsv="$out_dir/${SRA}.tsv"

    if is_tsv_effectively_done "$tsv"; then
      continue
    fi

    # Empty TSV: try to "seal" as NO_HITS based on the log
    if [[ -f "$tsv" && ! -s "$tsv" ]]; then
      if [[ -f "$local_log" ]] && log_says_no_hits_for_isca "$local_log" "$SRA" "$ISCA"; then
        mkdir -p "$out_dir"
        seal_no_hits_tsv "$tsv" "$SRA" "$ISCA"
        sealed_count=$((sealed_count + 1))
        continue
      fi
    fi

    # still missing
    all_done=0
    missing_count=$((missing_count + 1))
  done

  if [[ "$all_done" -eq 1 ]]; then
    echo "[DONE] $SRA (sealed_no_hits=$sealed_count)" >> "$REPORT"
  else
    echo "$SRA" >> "$NEW_PENDENTES"
    echo "[PEND] $SRA (missing=$missing_count, sealed_no_hits=$sealed_count, blast_started=$blast_started)" >> "$REPORT"
  fi

done < "$PENDENTES"

echo "[RECOVERY] Report: $REPORT"
echo "[RECOVERY] New pending list (candidate): $NEW_PENDENTES"
echo "[RECOVERY] Old pending line count: $(wc -l < "$PENDENTES" || echo 0)"
echo "[RECOVERY] New pending line count:   $(wc -l < "$NEW_PENDENTES" || echo 0)"

# Optional cleanup of orphan workdirs
if [[ "$CLEAN_ORPHAN_WORKDIRS" -eq 1 ]]; then
  echo "[RECOVERY] Cleaning up orphan workdirs (work_SRR*)..."
  find "$SSD_BASE" -maxdepth 1 -type d -name "work_SRR*" -print -exec rm -rf {} + 2>/dev/null || true
fi

# Optional cleanup of orphan fasterq.tmp.*
if [[ "$CLEAN_FASTERQ_TMP" -eq 1 ]]; then
  clean_orphan_fasterq_tmp "$SSD_BASE"
fi

# If dry-run, stop here
if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "[RECOVERY] DRY_RUN=1 -> will not overwrite pendentes.txt or run the orchestrator."
  exit 0
fi

# Swap pendentes.txt for the new one (backup already made)
cp -p "$NEW_PENDENTES" "$PENDENTES"
echo "[RECOVERY] pendentes.txt updated (backup in $BACKUP_DIR)."

# Run the original orchestrator
echo "[RECOVERY] Running $ORQ ..."
bash "$ORQ"
