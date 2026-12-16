#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analisar_tblastn_multiisca_corrigido.py

Fixes included:
- Robust TSV parser: accepts a header, accepts extra columns and ignores garbage.
- Skips any file that is not a .tsv (extra safety).
- Tolerant numeric conversions (does not break on 'N/A', '0.0', etc.).

Usage:
  python analisar_tblastn_multiisca_corrigido.py

Main parameters (adjust if needed):
  - TBLASTN_BASE_DIR: directory with per-bait outputs
  - ISCA_FASTA: fasta with bait IDs
  - ANALISE_BASE_DIR: output directory for the summaries
"""

import os
import glob
import csv

# Base directory where the tblastn multi-bait outputs are located:
# Expected something like: tblastn_multi_isca/BAIT_NAME/SRRxxxx.tsv
TBLASTN_BASE_DIR = "/media/naiad/Vishnu/BLASTs_RUNs/Versper_subgrups_BG_RP_P2_P3/tblastn_multi_isca"

# FASTA file with ALL baits (also used in the blast step)
ISCA_FASTA = "multi_isca.fasta"

# Base folder for the per-bait ANALYSES
# Ends up looking like: analise_tblastn_multi/BAIT_NAME/summary_per_SRA.tsv
ANALISE_BASE_DIR = "analise_tblastn_multi"


def _to_float(x, default=None):
    try:
        return float(x)
    except Exception:
        return default


def _to_int(x, default=None):
    try:
        # tolerates "12.0" coming from some intermediate processing
        return int(float(x))
    except Exception:
        return default


def ler_tsv_tblastn(caminho_tsv):
    """Reads a tblastn .tsv file.

    Accepts 3 common scenarios:
      1) No header, with (at least) the first 11 columns in order:
         qseqid sseqid pident length evalue bitscore qstart qend qlen sstart send
      2) With a header containing these names.
      3) With extra columns (e.g.: stitle, frames, slen, etc.).

    Returns a list of dictionaries with the 11 essential columns.
    """
    hits = []

    # Extra safety: if something wrong is passed in, don't blow up.
    if not caminho_tsv.lower().endswith(".tsv"):
        return hits

    if (not os.path.exists(caminho_tsv)) or os.path.getsize(caminho_tsv) == 0:
        return hits

    campos = [
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "evalue",
        "bitscore",
        "qstart",
        "qend",
        "qlen",
        "sstart",
        "send",
    ]

    with open(caminho_tsv, newline="") as f:
        reader = csv.reader(f, delimiter="\t")

        header = None
        header_map = None

        for row in reader:
            if not row:
                continue

            # Simple header detection
            if header is None and ("qseqid" in row and "sseqid" in row and "evalue" in row):
                header = row
                tmp = {name: header.index(name) for name in campos if name in header}
                # Only use the header if it has all the fields
                if len(tmp) == len(campos):
                    header_map = tmp
                else:
                    header_map = None
                continue

            # Extract values
            if header_map is not None:
                # by name (safer)
                vals = [row[header_map[c]] if header_map[c] < len(row) else "" for c in campos]
            else:
                # by position: take only the first 11 and ignore the rest
                if len(row) < 11:
                    continue
                vals = row[:11]

            qseqid, sseqid, pident, length, evalue, bitscore, qstart, qend, qlen, sstart, send = vals

            # Tolerant conversions
            pident_f = _to_float(pident, 0.0)
            length_i = _to_int(length, 0)
            evalue_f = _to_float(evalue, 1.0)
            bitscore_f = _to_float(bitscore, 0.0)
            qstart_i = _to_int(qstart, 0)
            qend_i = _to_int(qend, 0)
            qlen_i = _to_int(qlen, 0)
            sstart_i = _to_int(sstart, 0)
            send_i = _to_int(send, 0)

            hit = {
                "qseqid": qseqid,
                "sseqid": sseqid,
                "pident": pident_f,
                "length": length_i,
                "evalue": evalue_f,
                "bitscore": bitscore_f,
                "qstart": qstart_i,
                "qend": qend_i,
                "qlen": qlen_i,
                "sstart": sstart_i,
                "send": send_i,
            }
            hits.append(hit)

    return hits


def ler_nomes_iscas(fasta_path):
    """Reads the multi-bait FASTA and returns a list with the IDs (headers without '>')."""
    iscas = []
    if not os.path.exists(fasta_path):
        raise FileNotFoundError(f"Bait FASTA file not found: {fasta_path}")

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                isca_id = line[1:].strip()
                if isca_id:
                    iscas.append(isca_id)
    return iscas


def analisar_isca(isca_id):
    """Analyzes all the .tsv files for a given bait.

    Expects:
        TBLASTN_BASE_DIR / isca_id / *.tsv

    Generates:
        ANALISE_BASE_DIR / isca_id / summary_per_SRA.tsv
        ANALISE_BASE_DIR / isca_id / summary_all_hits.tsv
    """
    tblastn_dir = os.path.join(TBLASTN_BASE_DIR, isca_id)

    if not os.path.isdir(tblastn_dir):
        print(f"[{isca_id}] WARNING: directory {tblastn_dir} does not exist. Skipping bait.")
        return

    # Glob already ignores fasta/txt/log etc. (extra defense is in ler_tsv_tblastn)
    tsv_files = sorted(glob.glob(os.path.join(tblastn_dir, "*.tsv")))
    if not tsv_files:
        print(f"[{isca_id}] WARNING: no .tsv found in {tblastn_dir}. Skipping bait.")
        return

    out_dir = os.path.join(ANALISE_BASE_DIR, isca_id)
    os.makedirs(out_dir, exist_ok=True)

    out_sra_summary = os.path.join(out_dir, "summary_per_SRA.tsv")
    out_global_hits = os.path.join(out_dir, "summary_all_hits.tsv")

    per_sra = {}   # sra_id -> stats
    all_hits = []  # global hits, tagged with SRA

    for caminho in tsv_files:
        basename = os.path.basename(caminho)
        sra_id = os.path.splitext(basename)[0]

        hits = ler_tsv_tblastn(caminho)

        if not hits:
            per_sra[sra_id] = {
                "sra": sra_id,
                "n_hits": 0,
                "max_length": 0,
                "max_bitscore": 0.0,
                "sum_length": 0,
                "mean_pident": 0.0,
                "qlen": 0,
                "best_qseqid": "",
            }
            continue

        n_hits = len(hits)
        max_length = max(h["length"] for h in hits)
        max_bitscore = max(h["bitscore"] for h in hits)
        sum_length = sum(h["length"] for h in hits)
        mean_pident = (sum(h["pident"] for h in hits) / n_hits) if n_hits else 0.0
        qlen = hits[0].get("qlen", 0) or 0

        best_hit = max(hits, key=lambda h: h["bitscore"])
        best_qseqid = best_hit.get("qseqid", "")

        per_sra[sra_id] = {
            "sra": sra_id,
            "n_hits": n_hits,
            "max_length": max_length,
            "max_bitscore": max_bitscore,
            "sum_length": sum_length,
            "mean_pident": mean_pident,
            "qlen": qlen,
            "best_qseqid": best_qseqid,
        }

        for h in hits:
            entry = h.copy()
            entry["sra"] = sra_id
            all_hits.append(entry)

    # Sort SRAs
    sra_list = list(per_sra.values())
    sra_list.sort(key=lambda d: (-d["n_hits"], -d["max_length"], -d["max_bitscore"]))

    with open(out_sra_summary, "w", newline="") as f_out:
        writer = csv.writer(f_out, delimiter="\t")
        writer.writerow([
            "sra",
            "n_hits",
            "max_length",
            "max_bitscore",
            "sum_length",
            "mean_pident",
            "qlen",
            "best_qseqid",
        ])
        for d in sra_list:
            writer.writerow([
                d["sra"],
                d["n_hits"],
                d["max_length"],
                f"{d['max_bitscore']:.2f}",
                d["sum_length"],
                f"{d['mean_pident']:.2f}",
                d["qlen"],
                d["best_qseqid"],
            ])

    print(f"[{isca_id}] Per-SRA summary saved to: {out_sra_summary}")

    # Global hits summary
    all_hits.sort(key=lambda h: -h["bitscore"])

    with open(out_global_hits, "w", newline="") as f_out:
        writer = csv.writer(f_out, delimiter="\t")
        writer.writerow([
            "sra",
            "qseqid",
            "qlen",
            "qstart",
            "qend",
            "sseqid",
            "sstart",
            "send",
            "length",
            "pident",
            "bitscore",
            "evalue",
        ])
        for h in all_hits:
            writer.writerow([
                h.get("sra", ""),
                h.get("qseqid", ""),
                h.get("qlen", 0),
                h.get("qstart", 0),
                h.get("qend", 0),
                h.get("sseqid", ""),
                h.get("sstart", 0),
                h.get("send", 0),
                h.get("length", 0),
                f"{h.get('pident', 0.0):.2f}",
                f"{h.get('bitscore', 0.0):.2f}",
                h.get("evalue", 1.0),
            ])

    print(f"[{isca_id}] Global hits summary saved to: {out_global_hits}")
    print(f"[{isca_id}] Total SRAs analyzed: {len(sra_list)}")
    print(f"[{isca_id}] Total hits: {len(all_hits)}\n")


def main():
    os.makedirs(ANALISE_BASE_DIR, exist_ok=True)

    iscas = ler_nomes_iscas(ISCA_FASTA)
    if not iscas:
        print("No bait found in the multi-bait FASTA. Check the file.")
        return

    print("Baits found in the FASTA:")
    for isca in iscas:
        print(f"  - {isca}")
    print()

    for isca in iscas:
        analisar_isca(isca)


if __name__ == "__main__":
    main()
