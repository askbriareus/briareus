#!/usr/bin/env bash
set -euo pipefail

echo "==============================================="
echo "[BRIAREUS] Global Orchestrator (4 classes)"
echo "==============================================="

# Master file of pending SRRs
PENDENTES="pendentes.txt"

# Full lists by size class
LISTA_MINI="sras_mini.txt"
LISTA_MEDIO="sras_medio.txt"
LISTA_GRANDE="sras_grande.txt"
LISTA_GIGANTE="sras_gigante.txt"

# Filtered lists (only pending SRRs in each class)
L_MINI="sras_mini_pendentes.txt"
L_MEDIO="sras_medio_pendentes.txt"
L_GRANDE="sras_grande_pendentes.txt"
L_GIGANTE="sras_gigante_pendentes.txt"

# Basic checks
if [[ ! -f "$PENDENTES" ]]; then
    echo "[ERROR] pendentes.txt not found." >&2
    exit 1
fi

for f in "$LISTA_MINI" "$LISTA_MEDIO" "$LISTA_GRANDE" "$LISTA_GIGANTE"; do
    if [[ ! -f "$f" ]]; then
        echo "[ERROR] List not found: $f" >&2
        exit 1
    fi
done

echo "[BRIAREUS] Cleaning size-class lists (intersection with pending)..."

grep -F -f "$PENDENTES" "$LISTA_MINI"    > "$L_MINI"    || true
grep -F -f "$PENDENTES" "$LISTA_MEDIO"   > "$L_MEDIO"   || true
grep -F -f "$PENDENTES" "$LISTA_GRANDE"  > "$L_GRANDE"  || true
grep -F -f "$PENDENTES" "$LISTA_GIGANTE" > "$L_GIGANTE" || true

echo "[BRIAREUS] Pending:"
echo "  MINI:    $(wc -l < "$L_MINI")"
echo "  MEDIUM:  $(wc -l < "$L_MEDIO")"
echo "  LARGE:   $(wc -l < "$L_GRANDE")"
echo "  GIANT:   $(wc -l < "$L_GIGANTE")"
echo ""

rodar_bloco() {
    local LISTA="$1"
    local SCRIPT="$2"
    local NOME="$3"

    local TOTAL
    TOTAL=$(wc -l < "$LISTA" || echo 0)

    if [[ "$TOTAL" -eq 0 ]]; then
        echo "[BRIAREUS] Block $NOME empty - skipping..."
        return
    fi

    echo "==============================================="
    echo "[BRIAREUS] Running block $NOME"
    echo "[BRIAREUS] SRRs: $TOTAL (script: $SCRIPT)"
    echo "==============================================="

    ./"$SCRIPT" "$LISTA"

    echo "[BRIAREUS] Block $NOME completed."
    echo ""
}

# FINAL ORDER (4 classes), with their specific scripts:
rodar_bloco "$L_MINI"    "run_tblastn_multibait_mini.sh"    "MINI"
rodar_bloco "$L_MEDIO"   "run_tblastn_multibait_medium.sh"   "MEDIUM"
rodar_bloco "$L_GRANDE"  "run_tblastn_multibait_large.sh"  "LARGE"
rodar_bloco "$L_GIGANTE" "run_tblastn_multibait_giant.sh" "GIANT"

echo "==============================================="
echo "[BRIAREUS] ALL BLOCKS FINISHED"
echo "==============================================="
