#!/bin/bash

###############################################
# CONFIGURATION
###############################################

# List of SRAs to process
SRA_LIST="/media/naiad/Vishnu/BLASTs_RUNs/Versper_subgrups_BG_RP_P2_P3/pendentes.txt"

# SRA (.sra) cache(s) - searched in order (1,2,3)
SRA_CACHES=(
  "/media/naiad/Gangotri/VESPER_GBoutP2/_sracache_only"
  "/media/naiad/Allahabad/VESPER_GBoutP3/_sracache_only"
)

# SSD working base
SSD_BASE="/media/naiad/Vishnu/BLASTs_RUNs/Versper_subgrups_BG_RP_P2_P3/"

# FASTA file with MULTIPLE baits (proteins)
ISCA_FASTA="/media/naiad/Vishnu/BLASTs_RUNs/Versper_subgrups_BG_RP_P2_P3/multi_isca.fasta"

# Base folder for tblastn outputs (subfolders per bait)
OUT_BASE="$SSD_BASE/tblastn_multi_isca"

# Logs folder
LOG_DIR="$OUT_BASE/logs"

# Parallelism
MAX_PARALLEL=24
FASTQ_THREADS=10     # for fasterq-dump
BLAST_THREADS=24     # for tblastn

###############################################
# MAIN FUNCTION FOR PROCESSING EACH SRA
###############################################


###############################################
# FUNCTION: locate .sra in multiple caches
###############################################
find_sra_path() {
    local SRA="$1"
    local base
    for base in "${SRA_CACHES[@]}"; do
        local candidate="$base/$SRA/$SRA.sra"
        if [[ -f "$candidate" ]]; then
            echo "$candidate"
            return 0
        fi
    done
    return 1
}

process_sra() {
    local SRA="$1"

    local LOGFILE="$LOG_DIR/${SRA}.log"

    echo "================================================"            | tee "$LOGFILE"
    echo "Processing SRA: $SRA"                                        | tee -a "$LOGFILE"
    echo "Log: $LOGFILE"                                              | tee -a "$LOGFILE"
    echo "================================================"            | tee -a "$LOGFILE"

    # 0) Check whether ALL .tsv files for ALL baits already exist
    local ALL_DONE=1
    if [[ -f "$ISCA_FASTA" ]]; then
        mapfile -t ISCAS < <(grep "^>" "$ISCA_FASTA" | sed 's/^>//' | awk '{print $1}')
    else
        echo "[$SRA] ERROR: Bait file not found: $ISCA_FASTA" | tee -a "$LOGFILE"
        return
    fi

    for ISCA in "${ISCAS[@]}"; do
        local OUT_DIR="$OUT_BASE/$ISCA"
        local TSV_OUT="$OUT_DIR/${SRA}.tsv"
        if [[ ! -f "$TSV_OUT" ]]; then
            ALL_DONE=0
            break
        fi
    done

    if [[ $ALL_DONE -eq 1 ]]; then
        echo "[$SRA] All tblastn outputs for all baits already exist. Skipping entirely." | tee -a "$LOGFILE"
        return
    fi

    ###############################################
    # 1) Prepare working directory
    ###############################################
    local WORKDIR="$SSD_BASE/work_${SRA}"
    echo "[$SRA] Preparing working directory: $WORKDIR" | tee -a "$LOGFILE"

    rm -rf "$WORKDIR"
    mkdir -p "$WORKDIR"

    ###############################################
    # 2) Copy .sra from cache (HDD) to SSD
    ###############################################
    local SRA_PATH
SRA_PATH=$(find_sra_path "$SRA")

if [[ -z "$SRA_PATH" ]]; then
    echo "[$SRA] ERROR: .sra file not found in any configured cache." | tee -a "$LOGFILE"
    echo "[$SRA] Caches checked: ${SRA_CACHES[*]}" | tee -a "$LOGFILE"
    rm -rf "$WORKDIR"
    return
fi

    echo "[$SRA] Copying SRA to SSD: $SRA_PATH -> $WORKDIR" | tee -a "$LOGFILE"
    cp -p "$SRA_PATH" "$WORKDIR/"

    if [[ $? -ne 0 ]]; then
        echo "[$SRA] ERROR: Failed to copy $SRA_PATH to $WORKDIR" | tee -a "$LOGFILE"
        rm -rf "$WORKDIR"
        return
    fi

    ###############################################
    # 3) Generate FASTQ with fasterq-dump (reuse if it already exists in SSD_BASE)
    ###############################################
    local FASTQ_FILE_GLOBAL_SINGLE="$SSD_BASE/${SRA}.fastq"
    local FASTQ_FILE_GLOBAL_PE1="$SSD_BASE/${SRA}_1.fastq"
    #local FASTQ_FILE_GLOBAL_PE2="$SSD_BASE/${SRA}_2.fastq"

    local FASTQ_FILE=""

    # If a FASTQ already exists in SSD_BASE, reuse it
    if [[ -s "$FASTQ_FILE_GLOBAL_SINGLE" ]]; then
        echo "[$SRA] Reusing existing single-end FASTQ in SSD_BASE: $FASTQ_FILE_GLOBAL_SINGLE" | tee -a "$LOGFILE"
        FASTQ_FILE="$FASTQ_FILE_GLOBAL_SINGLE"
    elif [[ -s "$FASTQ_FILE_GLOBAL_PE1" ]]; then
        echo "[$SRA] Reusing existing paired-end FASTQ (_1.fastq) in SSD_BASE: $FASTQ_FILE_GLOBAL_PE1" | tee -a "$LOGFILE"
        FASTQ_FILE="$FASTQ_FILE_GLOBAL_PE1"
    else
        echo "[$SRA] No pre-existing FASTQ found. Running fasterq-dump..." | tee -a "$LOGFILE"

        fasterq-dump \
            "$WORKDIR/$SRA.sra" \
            --outdir "$WORKDIR" \
            --threads "$FASTQ_THREADS" >>"$LOGFILE" 2>&1

        if [[ $? -ne 0 ]]; then
            echo "[$SRA] ERROR: fasterq-dump failed." | tee -a "$LOGFILE"
            cd /
            rm -rf "$WORKDIR"
            return
        fi

        if [[ -s "$WORKDIR/${SRA}.fastq" ]]; then
            FASTQ_FILE="$WORKDIR/${SRA}.fastq"
            cp -p "$WORKDIR/${SRA}.fastq" "$FASTQ_FILE_GLOBAL_SINGLE"
            echo "[$SRA] Single-end FASTQ generated and copied to SSD_BASE." | tee -a "$LOGFILE"
        elif [[ -s "$WORKDIR/${SRA}_1.fastq" ]]; then
            FASTQ_FILE="$WORKDIR/${SRA}_1.fastq"
            cp -p "$WORKDIR/${SRA}_1.fastq" "$FASTQ_FILE_GLOBAL_PE1"
            echo "[$SRA] Paired-end FASTQ (_1 file) generated and copied to SSD_BASE." | tee -a "$LOGFILE"
        else
            echo "[$SRA] ERROR: could not find FASTQ generated after fasterq-dump." | tee -a "$LOGFILE"
            cd /
            rm -rf "$WORKDIR"
            return
        fi
    fi

    echo "[$SRA] Using FASTQ: $FASTQ_FILE" | tee -a "$LOGFILE"

    ###############################################
    # 4) Create BLAST database (makeblastdb) from the FASTQ
    ###############################################
    local FASTA_FILE="$WORKDIR/${SRA}.fasta"
    echo "[$SRA] Converting FASTQ -> temporary FASTA for makeblastdb..." | tee -a "$LOGFILE"

    awk 'NR%4==1 {gsub(/^@/,">",$0); print; next} NR%4==2 {print}' "$FASTQ_FILE" > "$FASTA_FILE"

    local DB_PREFIX="$WORKDIR/${SRA}_db"

    echo "[$SRA] Creating BLAST database (makeblastdb)..." | tee -a "$LOGFILE"
    makeblastdb -in "$FASTA_FILE" -dbtype nucl -out "$DB_PREFIX" >>"$LOGFILE" 2>&1

    if [[ $? -ne 0 ]]; then
        echo "[$SRA] ERROR: makeblastdb failed." | tee -a "$LOGFILE"
        cd /
        rm -rf "$WORKDIR"
        return
    fi

    ###############################################
    # 5) Run tblastn for each bait
    ###############################################

    for ISCA in "${ISCAS[@]}"; do
        local OUT_DIR="$OUT_BASE/$ISCA"
        mkdir -p "$OUT_DIR"

        local TSV_OUT="$OUT_DIR/${SRA}.tsv"

        # If a non-empty TSV already exists, skip this bait
        if [[ -f "$TSV_OUT" ]]; then
            echo "[$SRA][$ISCA] Output already exists and is not empty. Skipping." | tee -a "$LOGFILE"
            continue
        fi

        ########################################
        # Extract the sequence for the specific bait
        ########################################
        local ISCA_TMP="$WORKDIR/isca_${ISCA}.fasta"

        awk -v target="$ISCA" '
            BEGIN { found=0 }
            /^>/ {
                if (found) exit
                if (substr($0,2) == target) { found=1; print }
                next
            }
            { if (found) print }
        ' "$ISCA_FASTA" > "$ISCA_TMP"

        if [[ ! -s "$ISCA_TMP" ]]; then
            echo "[$SRA][$ISCA] ERROR: could not extract the sequence for bait $ISCA from the multi_isca FASTA." | tee -a "$LOGFILE"
            rm -f "$ISCA_TMP"
            continue
        fi

        ########################################
        # Run tblastn
        ########################################
        echo "[$SRA][$ISCA] Running tblastn..." | tee -a "$LOGFILE"
        tblastn \
            -query "$ISCA_TMP" \
            -db "$DB_PREFIX" \
            -out "$TSV_OUT" \
            -evalue 1e-5 \
            -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
            -max_target_seqs 50000 \
            -num_threads "$BLAST_THREADS" >> "$LOGFILE" 2>&1

        if [[ $? -ne 0 ]]; then
            echo "[$SRA][$ISCA] ERROR: tblastn failed." | tee -a "$LOGFILE"
            rm -f "$ISCA_TMP"
            continue
        fi

        ########################################
        # NT extraction from FASTA_FILE
        ########################################
        if [[ -f "$TSV_OUT" ]]; then
            echo "[$SRA][$ISCA] tblastn completed successfully, TSV generated." | tee -a "$LOGFILE"

            local HITS_IDLIST="$OUT_DIR/${SRA}_${ISCA}_hits_ids.txt"
            local HITS_FASTA="$OUT_DIR/${SRA}_${ISCA}_hits_nt.fasta"

            # column 2 = sseqid (sequence ID in the FASTA generated from the FASTQ)
            awk '{print $2}' "$TSV_OUT" | sort -u > "$HITS_IDLIST"

            if [[ -s "$HITS_IDLIST" ]]; then
                echo "[$SRA][$ISCA] Extracting NT sequences of the hits to $HITS_FASTA (via FASTA_FILE)..." | tee -a "$LOGFILE"

                awk '
                    NR==FNR { ids[$1]=1; next }
                    /^>/ {
                        header=$0
                        gsub(/^>/,"",header)
                        split(header,a," ")
                        id=a[1]
                        keep = (id in ids)
                    }
                    keep { print }
                ' "$HITS_IDLIST" "$FASTA_FILE" > "$HITS_FASTA"

                if [[ -s "$HITS_FASTA" ]]; then
                    echo "[$SRA][$ISCA] NT hits FASTA saved to: $HITS_FASTA" | tee -a "$LOGFILE"
                else
                    echo "[$SRA][$ISCA] WARNING: IDs present, but the hits FASTA ended up empty." | tee -a "$LOGFILE"
                fi
            else
                echo "[$SRA][$ISCA] No sseqid found in the TSV to extract NT." | tee -a "$LOGFILE"
            fi
        else
            echo "[$SRA][$ISCA] tblastn completed, but the TSV is empty (no hits)." | tee -a "$LOGFILE"
        fi

        rm -f "$ISCA_TMP"
    done


    ###############################################
    # 6) FINAL CLEANUP
    ###############################################

    echo "[$SRA] Removing temporary files and BLAST database..." | tee -a "$LOGFILE"
    rm -f "$FASTA_FILE" "${DB_PREFIX}."*

    # --- DELETE FASTQ FROM CACHE IN SSD_BASE ---
    echo "[$SRA] Removing cached FASTQ in SSD_BASE..." | tee -a "$LOGFILE"
    rm -f "$FASTQ_FILE_GLOBAL_SINGLE" "$FASTQ_FILE_GLOBAL_PE1"
    # -----------------------------------------

    cd /
    rm -rf "$WORKDIR"

    echo "[$SRA] Finished." | tee -a "$LOGFILE"
}


###############################################
# PREP
###############################################

mkdir -p "$OUT_BASE"
mkdir -p "$LOG_DIR"

###############################################
# MAIN LOOP
###############################################

echo "===============================================" | tee -a "$LOG_DIR/MASTER.log"
echo "Starting MINI multi-bait processing"           | tee -a "$LOG_DIR/MASTER.log"
echo "SRA_LIST: $SRA_LIST"                           | tee -a "$LOG_DIR/MASTER.log"
echo "ISCA_FASTA: $ISCA_FASTA"                      | tee -a "$LOG_DIR/MASTER.log"
echo "OUT_BASE: $OUT_BASE"                          | tee -a "$LOG_DIR/MASTER.log"
echo "Date: $(date)"                                | tee -a "$LOG_DIR/MASTER.log"
echo "===============================================" | tee -a "$LOG_DIR/MASTER.log"

while read -r SRA; do
    [[ -z "$SRA" ]] && continue
    [[ "$SRA" =~ ^# ]] && continue

    while (( $(jobs -r | wc -l) >= MAX_PARALLEL )); do
        sleep 3
    done

    process_sra "$SRA" &
done < "$SRA_LIST"

wait

echo "=== ALL SRAs FROM $SRA_LIST HAVE BEEN PROCESSED (or skipped) ===" | tee -a "$LOG_DIR/MASTER.log"
