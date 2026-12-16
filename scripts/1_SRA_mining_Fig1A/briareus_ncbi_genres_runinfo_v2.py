#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
BRIAREUS - NCBI SRA discovery by list of genera/keywords (robust)

For each keyword (typically a genus name):
  1) Query NCBI SRA using E-utilities (esearch with usehistory=y)
  2) Download RunInfo (efetch rettype=runinfo) in chunks
  3) Save a raw RunInfo CSV:
       generos_runinfo/<Keyword>_SraRunInfo.csv
     (always created; if no hits, a single-row not_found CSV is written)

  4) Enrich RunInfo with BioSample-derived metadata (if BioSample accession exists):
       - organism (from BioSample Organism)
       - host
       - geo_loc_name
       - lat_lon
       - collection_date
     producing:
       generos_runinfo/<Keyword>_SraRunInfo_enriched.csv

  5) Produce a "manual-like" summary at the Experiment (SRX) level:
       generos_runinfo/<Keyword>_ManualLike.csv

Aggregated reports (across all keywords):
  - SRA_generos_found.csv              (raw consolidated rows, RUN-level)
  - BioSamples_SRA_generos_found.csv   (keyword -> BioSample UID -> linked SRA UIDs)
  - ManualLike_generos_found.csv       (optional consolidated SRX-level summary)

Notes:
  - BioSample enrichment uses efetch(db=biosample, retmode=xml) with caching.
  - Missing BioSample fields are left empty (NULL in spreadsheets).
"""

import argparse
import csv
import os
import re
import sys
import time
from typing import Dict, List, Optional, Tuple
import xml.etree.ElementTree as ET

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


# -------------------------
# Logging & utils
# -------------------------

def log(msg: str) -> None:
    print(f"[{time.strftime('%F %T')}] {msg}", file=sys.stderr)


def sanitize_filename(name: str) -> str:
    name = name.strip()
    name = re.sub(r"\s+", "_", name)
    name = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    name = re.sub(r"_+", "_", name)
    return name or "EMPTY"


def read_keyword_list(path: str) -> List[str]:
    if not os.path.isfile(path):
        raise FileNotFoundError(path)

    out: List[str] = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            out.append(s.split()[0].strip())

    if not out:
        raise ValueError("Input list is empty.")
    return out


def safe_int(x: str) -> int:
    try:
        return int(x)
    except Exception:
        return 0


def safe_float(x: str) -> float:
    try:
        return float(x)
    except Exception:
        return 0.0


# -------------------------
# NCBI client
# -------------------------

class NCBIClient:
    def __init__(
        self,
        email: Optional[str] = None,
        api_key: Optional[str] = None,
        tool: str = "briareus_generos_runinfo",
        timeout: int = 60,
        retries: int = 10,
        base_sleep: float = 0.45,
    ):
        self.email = email
        self.api_key = api_key
        self.tool = tool
        self.timeout = timeout
        self.retries = retries
        self.base_sleep = base_sleep
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": f"{tool} ({email or 'no_email'})"})

    def _with_common_params(self, params: Dict[str, str]) -> Dict[str, str]:
        p = dict(params)
        p["tool"] = self.tool
        if self.email:
            p["email"] = self.email
        if self.api_key:
            p["api_key"] = self.api_key
        return p

    def get(self, endpoint: str, params: Dict[str, str]) -> requests.Response:
        url = f"{EUTILS}/{endpoint}"
        params = self._with_common_params(params)

        last_err = None
        for attempt in range(1, self.retries + 1):
            time.sleep(self.base_sleep)
            try:
                r = self.session.get(url, params=params, timeout=self.timeout)
                if r.status_code == 200:
                    return r

                if r.status_code in (429, 500, 502, 503, 504):
                    log(f"NCBI HTTP {r.status_code} attempt {attempt}/{self.retries}")
                    time.sleep(min(2.0 * attempt, 20.0))
                    continue

                snippet = (r.text or "")[:500].replace("\n", " ")
                raise RuntimeError(f"NCBI HTTP {r.status_code} | {snippet}")

            except Exception as e:
                last_err = e
                log(f"Request error attempt {attempt}/{self.retries}: {e}")
                time.sleep(min(2.0 * attempt, 20.0))

        raise RuntimeError(f"NCBI request failed after {self.retries} attempts. Last error: {last_err}")

    def esearch_history(self, db: str, term: str) -> Tuple[int, str, str]:
        r = self.get("esearch.fcgi", {
            "db": db,
            "term": term,
            "retmode": "json",
            "retmax": "0",
            "usehistory": "y",
        })
        data = r.json()["esearchresult"]
        count = int(data.get("count", "0"))
        webenv = data.get("webenv", "")
        query_key = data.get("querykey", "")
        if count > 0 and (not webenv or not query_key):
            raise RuntimeError("esearch(usehistory=y) did not return WebEnv/QueryKey")
        return count, webenv, query_key

    def efetch_runinfo_chunk(self, webenv: str, query_key: str, retstart: int, retmax: int) -> str:
        r = self.get("efetch.fcgi", {
            "db": "sra",
            "rettype": "runinfo",
            "retmode": "text",
            "query_key": query_key,
            "WebEnv": webenv,
            "retstart": str(retstart),
            "retmax": str(retmax),
        })
        return r.text or ""

    def esearch_biosample_ids(self, term: str, retmax: int) -> List[str]:
        r = self.get("esearch.fcgi", {
            "db": "biosample",
            "term": term,
            "retmode": "json",
            "retmax": str(retmax),
        })
        return [str(x) for x in r.json()["esearchresult"].get("idlist", [])]

    def elink_biosample_to_sra_uids(self, biosample_uid: str) -> List[str]:
        r = self.get("elink.fcgi", {
            "dbfrom": "biosample",
            "db": "sra",
            "id": biosample_uid,
            "retmode": "json",
        })
        data = r.json()
        out: List[str] = []
        for ls in data.get("linksets", []):
            for db in ls.get("linksetdbs", []):
                out.extend([str(x) for x in db.get("links", [])])
        return sorted(set(out))

    def efetch_biosample_xml(self, accession_or_uid: str) -> str:
        # BioSample supports both uid and accession in "id="
        r = self.get("efetch.fcgi", {
            "db": "biosample",
            "id": accession_or_uid,
            "retmode": "xml",
        })
        return r.text or ""


# -------------------------
# RunInfo writing
# -------------------------

def write_not_found_runinfo(path: str, keyword: str, query: str) -> List[str]:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    header = ["keyword", "query", "status", "note"]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=header)
        w.writeheader()
        w.writerow({
            "keyword": keyword,
            "query": query,
            "status": "not_found",
            "note": "No SRA RunInfo returned for this query."
        })
    return header


def stream_runinfo_to_file(
    client: NCBIClient,
    keyword: str,
    query: str,
    out_path: str,
    count: int,
    webenv: str,
    query_key: str,
    chunk: int,
) -> Tuple[List[str], int]:
    """
    Fetches runinfo in chunks and writes a single CSV (no duplicated headers).
    Adds columns: keyword, query, status (RUN-level rows).
    Returns (header, n_data_rows).
    """
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    wrote_header = False
    header: List[str] = []
    data_rows = 0

    with open(out_path, "w", encoding="utf-8", newline="") as fout:
        writer: Optional[csv.DictWriter] = None

        retstart = 0
        while retstart < count:
            text = client.efetch_runinfo_chunk(webenv, query_key, retstart, chunk)
            lines = [ln for ln in text.splitlines() if ln.strip()]
            if not lines:
                retstart += chunk
                continue

            import io
            f = io.StringIO("\n".join(lines))
            reader = csv.DictReader(f)
            if not reader.fieldnames:
                retstart += chunk
                continue

            if not wrote_header:
                # extra columns first
                header = ["keyword", "query", "status"] + [h for h in reader.fieldnames if h not in ("keyword", "query", "status")]
                writer = csv.DictWriter(fout, fieldnames=header, extrasaction="ignore")
                writer.writeheader()
                wrote_header = True

            assert writer is not None

            for row in reader:
                row = {k: (v if v is not None else "") for k, v in row.items()}
                row["keyword"] = keyword
                row["query"] = query
                row["status"] = "ok"
                writer.writerow(row)
                data_rows += 1

            retstart += chunk

    return header, data_rows


# -------------------------
# BioSample parsing & enrichment
# -------------------------

BIOSAMPLE_FIELDS = [
    "bs_organism",
    "bs_host",
    "bs_geo_loc_name",
    "bs_lat_lon",
    "bs_collection_date",
]

ATTR_MAP = {
    "host": "bs_host",
    "geo_loc_name": "bs_geo_loc_name",
    "lat_lon": "bs_lat_lon",
    "collection_date": "bs_collection_date",
}


def parse_biosample_xml(xml_text: str) -> Dict[str, str]:
    """
    Parse BioSample XML and extract:
      - organism taxonomy_name (bs_organism)
      - Attributes: host, geo_loc_name, lat_lon, collection_date
    Missing fields -> "" (treated as NULL in spreadsheets)
    """
    out = {k: "" for k in BIOSAMPLE_FIELDS}
    xml_text = (xml_text or "").strip()
    if not xml_text:
        return out

    try:
        root = ET.fromstring(xml_text)
    except Exception:
        return out

    # Find Organism taxonomy_name
    org = root.find(".//BioSample/Description/Organism")
    if org is None:
        org = root.find(".//Organism")
    if org is not None:
        tax = org.attrib.get("taxonomy_name", "") or org.attrib.get("taxon_name", "")
        if tax:
            out["bs_organism"] = tax

    # Attributes
    for attr in root.findall(".//Attribute"):
        name = (attr.attrib.get("attribute_name") or attr.attrib.get("harmonized_name") or "").strip()
        if not name:
            continue
        if name in ATTR_MAP:
            val = (attr.text or "").strip()
            out[ATTR_MAP[name]] = val

    return out


def enrich_runinfo_with_biosample(
    client: NCBIClient,
    runinfo_csv: str,
    enriched_csv: str,
    biosample_col_candidates: List[str],
    cache: Dict[str, Dict[str, str]],
) -> Tuple[List[str], int, int]:
    """
    Reads RUN-level runinfo_csv, fetches BioSample XML once per unique BioSample,
    merges fields into rows, and writes enriched_csv.

    Returns:
      (enriched_header, n_rows_written, n_unique_biosamples_fetched)
    """
    os.makedirs(os.path.dirname(enriched_csv), exist_ok=True)

    # Determine BioSample column present
    with open(runinfo_csv, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise RuntimeError(f"RunInfo file has no header: {runinfo_csv}")
        fieldnames = reader.fieldnames

    biosample_col = None
    for c in biosample_col_candidates:
        if c in fieldnames:
            biosample_col = c
            break

    # New header = old + biosample fields (if not already there)
    enriched_header = list(fieldnames)
    for k in BIOSAMPLE_FIELDS:
        if k not in enriched_header:
            enriched_header.append(k)

    # First pass: collect unique BioSample IDs
    biosamples: List[str] = []
    if biosample_col:
        seen = set()
        with open(runinfo_csv, "r", encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f)
            for row in reader:
                bs = (row.get(biosample_col) or "").strip()
                if not bs:
                    continue
                if bs not in seen:
                    seen.add(bs)
                    biosamples.append(bs)

    # Fetch missing biosamples
    fetched = 0
    for bs in biosamples:
        if bs in cache:
            continue
        xml_text = client.efetch_biosample_xml(bs)
        cache[bs] = parse_biosample_xml(xml_text)
        fetched += 1

    # Second pass: write enriched
    rows_written = 0
    with open(runinfo_csv, "r", encoding="utf-8", newline="") as fin, \
         open(enriched_csv, "w", encoding="utf-8", newline="") as fout:
        reader = csv.DictReader(fin)
        writer = csv.DictWriter(fout, fieldnames=enriched_header, extrasaction="ignore")
        writer.writeheader()

        for row in reader:
            bs = (row.get(biosample_col) or "").strip() if biosample_col else ""
            add = cache.get(bs, {k: "" for k in BIOSAMPLE_FIELDS}) if bs else {k: "" for k in BIOSAMPLE_FIELDS}
            for k in BIOSAMPLE_FIELDS:
                row[k] = add.get(k, "")
            writer.writerow(row)
            rows_written += 1

    return enriched_header, rows_written, fetched


# -------------------------
# Manual-like SRX summary
# -------------------------

MANUAL_LIKE_BASE_FIELDS = [
    "keyword",
    "query",
    "Experiment",      # SRX
    "SRAStudy",        # SRP
    "BioProject",      # PRJNA
    "BioSample",       # SAMN
    "Sample",          # SRS
    "ScientificName",  # from RunInfo
    "bs_organism",
    "bs_host",
    "bs_geo_loc_name",
    "bs_lat_lon",
    "bs_collection_date",
    "Platform",
    "Model",
    "LibraryStrategy",
    "LibrarySelection",
    "LibrarySource",
    "LibraryLayout",
    "Run_count",
    "spots_total",
    "bases_total",
    "size_MB_total",
]


def manual_like_from_enriched(
    enriched_csv: str,
    out_csv: str,
) -> Tuple[List[str], int]:
    """
    Aggregates RUN-level rows into SRX-level summary, similar to NCBI RunSelector export.
    """
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)

    # Read & aggregate streaming (avoid pandas dependency)
    agg: Dict[str, Dict[str, object]] = {}

    with open(enriched_csv, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise RuntimeError(f"Enriched file has no header: {enriched_csv}")

        for row in reader:
            srx = (row.get("Experiment") or "").strip()
            if not srx:
                # Some not_found rows won't have Experiment
                continue

            if srx not in agg:
                # Initialize
                agg[srx] = {
                    "keyword": row.get("keyword", ""),
                    "query": row.get("query", ""),
                    "Experiment": srx,
                    "SRAStudy": row.get("SRAStudy", ""),
                    "BioProject": row.get("BioProject", ""),
                    "BioSample": row.get("BioSample", ""),
                    "Sample": row.get("Sample", ""),
                    "ScientificName": row.get("ScientificName", ""),
                    "bs_organism": row.get("bs_organism", ""),
                    "bs_host": row.get("bs_host", ""),
                    "bs_geo_loc_name": row.get("bs_geo_loc_name", ""),
                    "bs_lat_lon": row.get("bs_lat_lon", ""),
                    "bs_collection_date": row.get("bs_collection_date", ""),
                    "Platform": row.get("Platform", ""),
                    "Model": row.get("Model", ""),
                    "LibraryStrategy": row.get("LibraryStrategy", ""),
                    "LibrarySelection": row.get("LibrarySelection", ""),
                    "LibrarySource": row.get("LibrarySource", ""),
                    "LibraryLayout": row.get("LibraryLayout", ""),
                    "Run_ids": set(),  # type: ignore
                    "spots_total": 0,
                    "bases_total": 0,
                    "size_MB_total": 0.0,
                }

            a = agg[srx]

            run_id = (row.get("Run") or "").strip()
            if run_id:
                a["Run_ids"].add(run_id)  # type: ignore

            a["spots_total"] = int(a["spots_total"]) + safe_int(row.get("spots", "") or "0")
            a["bases_total"] = int(a["bases_total"]) + safe_int(row.get("bases", "") or "0")

            # size_MB may be absent; try common columns
            size_val = row.get("size_MB", "") or row.get("size_mb", "") or row.get("size", "")
            a["size_MB_total"] = float(a["size_MB_total"]) + safe_float(size_val)

            # Prefer to keep non-empty biosample fields if they appear later
            for k in ["bs_organism", "bs_host", "bs_geo_loc_name", "bs_lat_lon", "bs_collection_date"]:
                if not (a.get(k) or "") and (row.get(k) or ""):
                    a[k] = row.get(k, "")

    # Write
    header = MANUAL_LIKE_BASE_FIELDS
    rows_written = 0
    with open(out_csv, "w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(fout, fieldnames=header, extrasaction="ignore")
        w.writeheader()

        if not agg:
            # Create a minimal "not_found" row? Here: just empty file with header is fine.
            return header, 0

        for srx in sorted(agg.keys()):
            a = agg[srx]
            row = {
                "keyword": a.get("keyword", ""),
                "query": a.get("query", ""),
                "Experiment": a.get("Experiment", ""),
                "SRAStudy": a.get("SRAStudy", ""),
                "BioProject": a.get("BioProject", ""),
                "BioSample": a.get("BioSample", ""),
                "Sample": a.get("Sample", ""),
                "ScientificName": a.get("ScientificName", ""),
                "bs_organism": a.get("bs_organism", ""),
                "bs_host": a.get("bs_host", ""),
                "bs_geo_loc_name": a.get("bs_geo_loc_name", ""),
                "bs_lat_lon": a.get("bs_lat_lon", ""),
                "bs_collection_date": a.get("bs_collection_date", ""),
                "Platform": a.get("Platform", ""),
                "Model": a.get("Model", ""),
                "LibraryStrategy": a.get("LibraryStrategy", ""),
                "LibrarySelection": a.get("LibrarySelection", ""),
                "LibrarySource": a.get("LibrarySource", ""),
                "LibraryLayout": a.get("LibraryLayout", ""),
                "Run_count": len(a.get("Run_ids", set())),  # type: ignore
                "spots_total": int(a.get("spots_total", 0)),
                "bases_total": int(a.get("bases_total", 0)),
                "size_MB_total": float(a.get("size_MB_total", 0.0)),
            }
            w.writerow(row)
            rows_written += 1

    return header, rows_written


# -------------------------
# Main
# -------------------------

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("-i", "--input", required=True, help="Input file with 1 keyword/genus per line")
    ap.add_argument("-o", "--outdir", default=".", help="Output directory")
    ap.add_argument("--runinfo-dir", default="generos_runinfo", help="Folder for per-keyword outputs")

    ap.add_argument("--email", default=None, help="Email (recommended by NCBI)")
    ap.add_argument("--api-key", default=None, help="NCBI API key (optional)")
    ap.add_argument("--tool", default="briareus_generos_runinfo", help="tool= for NCBI")

    ap.add_argument("--timeout", type=int, default=60)
    ap.add_argument("--retries", type=int, default=10)
    ap.add_argument("--sleep", type=float, default=0.45)

    ap.add_argument("--chunk", type=int, default=5000, help="RunInfo efetch retmax per chunk")
    ap.add_argument("--biosample-retmax", type=int, default=20000, help="Max BioSamples per keyword (db=biosample)")
    ap.add_argument("--query-template", default="{g}[Organism] OR {g}[All Fields]", help="Query template; use {g}")

    ap.add_argument("--no-biosample-enrich", action="store_true", help="Skip BioSample enrichment step")
    ap.add_argument("--no-manual-like", action="store_true", help="Skip SRX-level ManualLike output")
    ap.add_argument("--manual-like-global", action="store_true", help="Also write ManualLike_generos_found.csv")

    args = ap.parse_args()

    keywords = read_keyword_list(args.input)

    base_out = os.path.abspath(args.outdir)
    runinfo_dir = os.path.join(base_out, args.runinfo_dir)
    os.makedirs(runinfo_dir, exist_ok=True)

    raw_agg_path = os.path.join(base_out, "SRA_generos_found.csv")
    bios_agg_path = os.path.join(base_out, "BioSamples_SRA_generos_found.csv")
    manual_global_path = os.path.join(base_out, "ManualLike_generos_found.csv")

    client = NCBIClient(
        email=args.email,
        api_key=args.api_key,
        tool=args.tool,
        timeout=args.timeout,
        retries=args.retries,
        base_sleep=args.sleep,
    )

    log(f"Keywords: {len(keywords)}")
    log(f"Per-keyword outputs: {runinfo_dir}")

    # Aggregate writers
    raw_agg_file = open(raw_agg_path, "w", newline="", encoding="utf-8")
    raw_agg_writer: Optional[csv.DictWriter] = None

    bios_agg_file = open(bios_agg_path, "w", newline="", encoding="utf-8")
    bios_writer = csv.DictWriter(bios_agg_file, fieldnames=["keyword", "query", "biosample_uid", "status", "sra_uids"])
    bios_writer.writeheader()

    manual_global_file = open(manual_global_path, "w", newline="", encoding="utf-8") if args.manual_like_global else None
    manual_global_writer: Optional[csv.DictWriter] = None

    # BioSample cache across keywords (important)
    biosample_cache: Dict[str, Dict[str, str]] = {}

    try:
        for idx, kw in enumerate(keywords, start=1):
            kw = kw.strip()
            if not kw:
                continue

            query = args.query_template.format(g=kw)
            log(f"[{idx}/{len(keywords)}] {kw} | query={query}")

            count, webenv, query_key = client.esearch_history("sra", query)
            log(f"  SRA count={count}")

            raw_path = os.path.join(runinfo_dir, f"{sanitize_filename(kw)}_SraRunInfo.csv")
            enriched_path = os.path.join(runinfo_dir, f"{sanitize_filename(kw)}_SraRunInfo_enriched.csv")
            manual_path = os.path.join(runinfo_dir, f"{sanitize_filename(kw)}_ManualLike.csv")

            if count <= 0:
                header = write_not_found_runinfo(raw_path, kw, query)

                # raw aggregate init
                if raw_agg_writer is None:
                    raw_agg_writer = csv.DictWriter(raw_agg_file, fieldnames=header, extrasaction="ignore")
                    raw_agg_writer.writeheader()

                with open(raw_path, "r", encoding="utf-8", newline="") as fin:
                    for row in csv.DictReader(fin):
                        raw_agg_writer.writerow(row)

                # BioSample aggregate (none)
                bios_writer.writerow({
                    "keyword": kw,
                    "query": query,
                    "biosample_uid": "",
                    "status": "biosample_not_found",
                    "sra_uids": ""
                })

                # Optional: still create empty manual-like with header
                if not args.no_manual_like:
                    with open(manual_path, "w", encoding="utf-8", newline="") as fout:
                        w = csv.DictWriter(fout, fieldnames=MANUAL_LIKE_BASE_FIELDS)
                        w.writeheader()

                # Optional: enriched = same as raw (not_found)
                if not args.no_biosample_enrich:
                    # Just copy raw to enriched and add biosample columns empty
                    with open(raw_path, "r", encoding="utf-8", newline="") as fin, \
                         open(enriched_path, "w", encoding="utf-8", newline="") as fout:
                        r = csv.DictReader(fin)
                        base = r.fieldnames or []
                        out_header = list(base) + [c for c in BIOSAMPLE_FIELDS if c not in base]
                        w = csv.DictWriter(fout, fieldnames=out_header, extrasaction="ignore")
                        w.writeheader()
                        for row in r:
                            for c in BIOSAMPLE_FIELDS:
                                row[c] = ""
                            w.writerow(row)

                continue

            # Fetch RunInfo
            header, nrows = stream_runinfo_to_file(
                client=client,
                keyword=kw,
                query=query,
                out_path=raw_path,
                count=count,
                webenv=webenv,
                query_key=query_key,
                chunk=args.chunk,
            )
            log(f"  RunInfo rows written={nrows} -> {raw_path}")

            # Raw aggregate init
            if raw_agg_writer is None:
                raw_agg_writer = csv.DictWriter(raw_agg_file, fieldnames=header, extrasaction="ignore")
                raw_agg_writer.writeheader()

            with open(raw_path, "r", encoding="utf-8", newline="") as fin:
                for row in csv.DictReader(fin):
                    raw_agg_writer.writerow(row)

            # BioSample aggregate (keyword-level inventory)
            biosample_uids = client.esearch_biosample_ids(query, retmax=args.biosample_retmax)
            log(f"  BioSamples (esearch db=biosample)={len(biosample_uids)}")

            if not biosample_uids:
                bios_writer.writerow({
                    "keyword": kw,
                    "query": query,
                    "biosample_uid": "",
                    "status": "biosample_not_found",
                    "sra_uids": ""
                })
            else:
                for bs_uid in biosample_uids:
                    sra_uids = client.elink_biosample_to_sra_uids(bs_uid)
                    status = "ok" if sra_uids else "biosample_no_sra"
                    bios_writer.writerow({
                        "keyword": kw,
                        "query": query,
                        "biosample_uid": bs_uid,
                        "status": status,
                        "sra_uids": ";".join(sra_uids)
                    })

            # Enrich with BioSample metadata
            if args.no_biosample_enrich:
                enriched_path = raw_path
            else:
                _, wrote, fetched = enrich_runinfo_with_biosample(
                    client=client,
                    runinfo_csv=raw_path,
                    enriched_csv=enriched_path,
                    biosample_col_candidates=["BioSample", "BioSampleAccn", "biosample", "biosample_accession"],
                    cache=biosample_cache,
                )
                log(f"  Enriched rows written={wrote} | unique BioSamples fetched now={fetched} -> {enriched_path}")

            # Manual-like SRX summary
            if not args.no_manual_like:
                _, mrows = manual_like_from_enriched(enriched_path, manual_path)
                log(f"  ManualLike SRX rows written={mrows} -> {manual_path}")

                if args.manual_like_global:
                    # Append to global manual-like
                    with open(manual_path, "r", encoding="utf-8", newline="") as fin:
                        reader = csv.DictReader(fin)
                        if manual_global_writer is None:
                            manual_global_writer = csv.DictWriter(manual_global_file, fieldnames=reader.fieldnames or MANUAL_LIKE_BASE_FIELDS, extrasaction="ignore")  # type: ignore
                            manual_global_writer.writeheader()
                        for row in reader:
                            manual_global_writer.writerow(row)

        log("Done.")

    finally:
        raw_agg_file.close()
        bios_agg_file.close()
        if manual_global_file is not None:
            manual_global_file.close()


if __name__ == "__main__":
    main()
