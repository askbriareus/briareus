#!/usr/bin/env python3
import os
import glob
import csv

# Base directory where the tblastn multi-bait outputs are located
TBLASTN_BASE_DIR = "tblastn_multi_isca"

# FASTA with all baits (queries)
ISCA_FASTA = "multi_isca.fasta"

# Output directory
OUT_BASE_DIR = "coverage_filter"

# Minimum coverage threshold (e.g.: 0.70 = 70%)
COVERAGE_MIN = 0.70


def ler_nomes_iscas(fasta_path):
    iscas = []
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                iscas.append(line[1:].strip())
    return iscas


def ler_tamanhos_iscas(fasta_path):
    tamanhos = {}
    cur_id = None
    cur_seq = []

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    tamanhos[cur_id] = len("".join(cur_seq))
                cur_id = line[1:].strip()
                cur_seq = []
            else:
                cur_seq.append(line)

    if cur_id is not None:
        tamanhos[cur_id] = len("".join(cur_seq))

    return tamanhos


def ler_hits_tsv(caminho_tsv):
    """
    Reads a tblastn TSV:
    outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
    Returns a list of (qstart, qend)
    """
    hits = []

    if not os.path.exists(caminho_tsv) or os.path.getsize(caminho_tsv) == 0:
        return hits

    with open(caminho_tsv) as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row or len(row) < 8:
                continue
            try:
                qstart = int(row[6])
                qend = int(row[7])
            except ValueError:
                continue
            hits.append((qstart, qend))

    return hits


def calcular_cobertura(hits, qlen):
    if not hits or qlen <= 0:
        return 0, 0.0, 0

    intervals = []
    for qs, qe in hits:
        start = min(qs, qe)
        end = max(qs, qe)
        start = max(1, min(start, qlen))
        end = max(1, min(end, qlen))
        if end >= start:
            intervals.append((start, end))

    if not intervals:
        return 0, 0.0, 0

    intervals.sort()
    merged = []
    cur_start, cur_end = intervals[0]

    for s, e in intervals[1:]:
        if s <= cur_end + 1:
            cur_end = max(cur_end, e)
        else:
            merged.append((cur_start, cur_end))
            cur_start, cur_end = s, e
    merged.append((cur_start, cur_end))

    covered_len = sum(e - s + 1 for s, e in merged)
    coverage_frac = covered_len / float(qlen)

    return covered_len, coverage_frac, len(merged)


def analisar_isca(isca_id, tamanhos_iscas):
    tblastn_dir = os.path.join(TBLASTN_BASE_DIR, isca_id)
    if not os.path.isdir(tblastn_dir):
        print(f"[{isca_id}] Directory not found, skipping.")
        return

    qlen = tamanhos_iscas.get(isca_id)
    if qlen is None:
        print(f"[{isca_id}] Bait length not found in the FASTA.")
        return

    os.makedirs(OUT_BASE_DIR, exist_ok=True)
    out_dir = os.path.join(OUT_BASE_DIR, isca_id)
    os.makedirs(out_dir, exist_ok=True)

    tsv_files = sorted(glob.glob(os.path.join(tblastn_dir, "*.tsv")))
    if not tsv_files:
        print(f"[{isca_id}] No TSV found.")
        return

    resumo_path = os.path.join(out_dir, "coverage_summary.tsv")
    bons_path = os.path.join(out_dir, f"good_sras_{int(COVERAGE_MIN*100)}pct.txt")

    resumo_rows = []
    bons_sras = []

    print(f"\n[{isca_id}] Analyzing {len(tsv_files)} SRAs...")

    for caminho in tsv_files:
        sra_id = os.path.splitext(os.path.basename(caminho))[0]
        hits = ler_hits_tsv(caminho)

        if not hits:
            resumo_rows.append([sra_id, 0, 0.0, 0, 0, "NO_HITS"])
            continue

        covered_len, coverage_frac, n_intervals = calcular_cobertura(hits, qlen)
        n_hits = len(hits)

        status = "OK" if coverage_frac >= COVERAGE_MIN else "LOW_COV"
        resumo_rows.append([sra_id, covered_len, coverage_frac, n_intervals, n_hits, status])

        if coverage_frac >= COVERAGE_MIN:
            bons_sras.append(sra_id)

    resumo_rows.sort(key=lambda r: (-r[2], -r[4]))

    with open(resumo_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sra", "covered_len", "coverage_frac", "n_intervals", "n_hits", "status"])
        for r in resumo_rows:
            w.writerow([r[0], r[1], f"{r[2]:.4f}", r[3], r[4], r[5]])

    with open(bons_path, "w") as f:
        for sra in bons_sras:
            f.write(sra + "\n")

    print(f"[{isca_id}] OK - {len(bons_sras)} SRAs >= {int(COVERAGE_MIN*100)}%")


def main():
    iscas = ler_nomes_iscas(ISCA_FASTA)
    tamanhos = ler_tamanhos_iscas(ISCA_FASTA)

    print("Baits found:")
    for i in iscas:
        print("  -", i)

    print(f"\nUsing coverage threshold: {int(COVERAGE_MIN*100)}%")

    for isca in iscas:
        analisar_isca(isca, tamanhos)


if __name__ == "__main__":
    main()
