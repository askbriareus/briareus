#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Generates 3 files from:
  1) saida.csv (in the base folder)
  2) biosample/ subfolder with RUN_BIOSAMPLE.txt files

Outputs:
  - names_versao1.csv
  - bio_ssample_infos.csv
  - metagenomes_info.csv

Main rules:
  - names_versao1.csv: RUN, Biosample, Organism
    * if Organism is empty -> unknown
    * if Organism indicates metagenome/virome -> Metagenome
  - bio_ssample_infos.csv: RUN, Biosample, Organism, host, taxonomy_id, isolate, geo_loc_name, lat_lon
  - metagenomes_info.csv: subset of bio_ssample_infos.csv containing only the RUNs
    flagged as Metagenome in names_versao1.csv

Usage:
  python3 briareus_build_names_and_biosample_tables.py

Or:
  python3 briareus_build_names_and_biosample_tables.py \
      --base /path/to/base \
      --input saida.csv \
      --biosample-dir biosample
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


# ------------------------------
# General utilities
# ------------------------------

def clean_text(value: object) -> str:
    if value is None:
        return ""
    return re.sub(r"\s+", " ", str(value).strip())


def norm_header(value: str) -> str:
    value = clean_text(value).lower()
    value = value.replace("_", " ")
    return re.sub(r"\s+", " ", value)


METAGENOME_PATTERNS = [
    r"\bmetagenome\b",
    r"\bviral\s+metagenome\b",
    r"\bvirome\b",
    r"\bmetagenomic\b",
]


def normalize_organism_for_names(value: str) -> str:
    text = clean_text(value)
    if not text:
        return "unknown"

    low = text.lower()
    for pattern in METAGENOME_PATTERNS:
        if re.search(pattern, low, flags=re.IGNORECASE):
            return "Metagenome"
    return text


# ------------------------------
# Reading the main CSV
# ------------------------------

def sniff_dialect(sample: str) -> csv.Dialect:
    try:
        return csv.Sniffer().sniff(sample, delimiters=",;\t")
    except Exception:
        class SimpleDialect(csv.excel):
            delimiter = ","
        return SimpleDialect()


EXPECTED_MAIN_COLS = {
    "run": ["run"],
    "biosample": ["biosample", "bio sample"],
    "organism": ["organism"],
}


def resolve_column_index(fieldnames: Sequence[str], canonical: str, fallback_index: Optional[int] = None) -> Optional[str]:
    normalized = {norm_header(name): name for name in fieldnames if name is not None}
    for candidate in EXPECTED_MAIN_COLS[canonical]:
        if candidate in normalized:
            return normalized[candidate]
    if fallback_index is not None and 0 <= fallback_index < len(fieldnames):
        return fieldnames[fallback_index]
    return None


def read_main_csv(csv_path: Path) -> Tuple[List[Dict[str, str]], List[str], str, str, str]:
    text_sample = csv_path.read_text(encoding="utf-8-sig", errors="replace")[:8192]
    dialect = sniff_dialect(text_sample)

    with csv_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, dialect=dialect)
        if not reader.fieldnames:
            raise ValueError(f"CSV has no header: {csv_path}")

        run_col = resolve_column_index(reader.fieldnames, "run", fallback_index=0)
        biosample_col = resolve_column_index(reader.fieldnames, "biosample", fallback_index=1)
        organism_col = resolve_column_index(reader.fieldnames, "organism", fallback_index=3)

        if not run_col or not biosample_col or not organism_col:
            raise ValueError(
                "Could not locate the required columns in the CSV. "
                f"Found: {reader.fieldnames}"
            )

        rows: List[Dict[str, str]] = []
        for row in reader:
            run = clean_text(row.get(run_col, ""))
            biosample = clean_text(row.get(biosample_col, ""))
            organism = clean_text(row.get(organism_col, ""))
            if not run and not biosample and not organism:
                continue
            rows.append({
                "RUN": run,
                "Biosample": biosample,
                "Organism": normalize_organism_for_names(organism),
            })

    return rows, reader.fieldnames, run_col, biosample_col, organism_col


# ------------------------------
# Writing names_versao1.csv
# ------------------------------

def write_names_csv(rows: Sequence[Dict[str, str]], out_path: Path) -> None:
    fieldnames = ["RUN", "Biosample", "Organism"]
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


# ------------------------------
# Parsing the BioSample TXT files
# ------------------------------

def parse_key_value_lines(txt_path: Path) -> Dict[str, str]:
    meta: Dict[str, str] = {}
    with txt_path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("=="):
                continue
            if ":" not in line:
                continue
            key, value = line.split(":", 1)
            key = norm_header(key)
            value = clean_text(value)
            if key and key not in meta:
                meta[key] = value
            elif key and value and not meta.get(key):
                meta[key] = value
    return meta


def parse_run_biosample_from_filename(txt_path: Path) -> Tuple[str, str]:
    stem = txt_path.stem
    if "_" in stem:
        run, biosample = stem.split("_", 1)
        return clean_text(run), clean_text(biosample)
    return clean_text(stem), ""


def pick_first(meta: Dict[str, str], keys: Iterable[str]) -> str:
    for key in keys:
        norm = norm_header(key)
        value = clean_text(meta.get(norm, ""))
        if value:
            return value
    return ""


def extract_geo_loc_name(meta: Dict[str, str]) -> str:
    direct = pick_first(meta, [
        "geo_loc_name",
        "geo loc name",
        "geographic location (region and locality)",
        "geographic location",
        "geographic location (country and/or sea)",
    ])
    return direct


def extract_lat_lon(meta: Dict[str, str]) -> str:
    direct = pick_first(meta, [
        "lat_lon",
        "lat lon",
    ])
    if direct:
        return direct

    lat = pick_first(meta, [
        "geographic location (latitude)",
        "latitude",
        "lat",
    ])
    lon = pick_first(meta, [
        "geographic location (longitude)",
        "longitude",
        "lon",
        "long",
    ])
    if lat and lon:
        return f"{lat}, {lon}"
    return lat or lon or ""


def biosample_txt_to_row(txt_path: Path) -> Dict[str, str]:
    meta = parse_key_value_lines(txt_path)
    run_from_name, biosample_from_name = parse_run_biosample_from_filename(txt_path)

    run = pick_first(meta, ["Run"]) or run_from_name
    biosample = pick_first(meta, ["BioSample", "id_biosample"]) or biosample_from_name
    organism = pick_first(meta, ["organism", "scientific_name"])
    host = pick_first(meta, ["host", "host scientific name", "host common name"])
    taxonomy_id = pick_first(meta, ["taxonomy_id", "taxid", "taxonomy id"])
    isolate = pick_first(meta, ["isolate"])
    geo_loc_name = extract_geo_loc_name(meta)
    lat_lon = extract_lat_lon(meta)

    return {
        "RUN": run,
        "Biosample": biosample,
        "Organism": organism,
        "host": host,
        "taxonomy_id": taxonomy_id,
        "isolate": isolate,
        "geo_loc_name": geo_loc_name,
        "lat_lon": lat_lon,
    }


# ------------------------------
# Writing the BioSample CSVs
# ------------------------------

def write_biosample_info_csv(rows: Sequence[Dict[str, str]], out_path: Path) -> None:
    fieldnames = [
        "RUN", "Biosample", "Organism", "host",
        "taxonomy_id", "isolate", "geo_loc_name", "lat_lon"
    ]
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


# ------------------------------
# Main program
# ------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description="Generates the names_versao1 and BioSample tables from saida.csv + biosample/*.txt")
    parser.add_argument("--base", default=".", help="Base folder containing saida.csv and the biosample/ subfolder")
    parser.add_argument("--input", default="saida.csv", help="Name of the main CSV inside the base folder")
    parser.add_argument("--biosample-dir", default="biosample", help="Subfolder with the RUN_BIOSAMPLE.txt files")
    parser.add_argument("--out-names", default="names_versao1.csv", help="Output for the first CSV")
    parser.add_argument("--out-biosample", default="bio_ssample_infos.csv", help="Output CSV with the info from the TXT files")
    parser.add_argument("--out-metagenomes", default="metagenomes_info.csv", help="Output for the metagenome subset")
    args = parser.parse_args()

    base = Path(args.base).resolve()
    input_csv = base / args.input
    biosample_dir = base / args.biosample_dir
    out_names = base / args.out_names
    out_biosample = base / args.out_biosample
    out_metagenomes = base / args.out_metagenomes

    if not input_csv.exists():
        print(f"[ERROR] Main CSV not found: {input_csv}", file=sys.stderr)
        return 1
    if not biosample_dir.exists() or not biosample_dir.is_dir():
        print(f"[ERROR] biosample folder not found: {biosample_dir}", file=sys.stderr)
        return 1

    print(f"[INFO] Reading main CSV: {input_csv}")
    names_rows, fieldnames, run_col, biosample_col, organism_col = read_main_csv(input_csv)
    print(f"[INFO] Columns used in the main CSV: Run={run_col!r}, BioSample={biosample_col!r}, Organism={organism_col!r}")
    print(f"[INFO] Rows read from the main CSV: {len(names_rows)}")

    print(f"[INFO] Writing: {out_names.name}")
    write_names_csv(names_rows, out_names)

    metagenome_runs = {
        row["RUN"] for row in names_rows
        if clean_text(row.get("Organism", "")).lower() == "metagenome"
    }
    print(f"[INFO] RUNs flagged as Metagenome: {len(metagenome_runs)}")

    txt_files = sorted(biosample_dir.glob("*.txt"))
    print(f"[INFO] .txt files found in biosample/: {len(txt_files)}")

    biosample_rows: List[Dict[str, str]] = []
    for i, txt_path in enumerate(txt_files, start=1):
        print(f"[{i}/{len(txt_files)}] Processing {txt_path.name}")
        try:
            row = biosample_txt_to_row(txt_path)
            biosample_rows.append(row)
        except Exception as exc:
            print(f"[WARNING] Failed to process {txt_path.name}: {exc}", file=sys.stderr)

    print(f"[INFO] Writing: {out_biosample.name}")
    write_biosample_info_csv(biosample_rows, out_biosample)

    metagenome_rows = [row for row in biosample_rows if clean_text(row.get("RUN", "")) in metagenome_runs]
    print(f"[INFO] BioSample rows belonging to metagenomes: {len(metagenome_rows)}")

    print(f"[INFO] Writing: {out_metagenomes.name}")
    write_biosample_info_csv(metagenome_rows, out_metagenomes)

    print("[OK] Done.")
    print(f"[OK] names_versao1.csv: {out_names}")
    print(f"[OK] bio_ssample_infos.csv: {out_biosample}")
    print(f"[OK] metagenomes_info.csv: {out_metagenomes}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
