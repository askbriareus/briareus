#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import csv
import re
import sys
import time
from typing import Dict, List, Tuple

try:
    import requests
except ImportError:
    print("ERROR: missing package 'requests'. Install with: pip install requests", file=sys.stderr)
    sys.exit(2)

ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH  = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

def read_accessions(list_path: str) -> List[str]:
    accs = []
    with open(list_path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            s = s.split()[0].upper()
            accs.append(s)
    # dedup while preserving order
    seen = set()
    out = []
    for a in accs:
        if a not in seen:
            seen.add(a)
            out.append(a)
    return out

def chunk_list(xs: List[str], n: int) -> List[List[str]]:
    return [xs[i:i+n] for i in range(0, len(xs), n)]

def requests_with_retry(method: str, url: str, *, data=None, params=None, timeout=60, max_tries=6, sleep=0.8, headers=None):
    last = None
    for i in range(max_tries):
        try:
            r = requests.request(method, url, data=data, params=params, timeout=timeout, headers=headers)
            # 429/5xx: retry
            if r.status_code in (429, 500, 502, 503, 504):
                last = r
                time.sleep(sleep * (1.8 ** i))
                continue
            r.raise_for_status()
            return r
        except Exception as e:
            last = e
            time.sleep(sleep * (1.8 ** i))
    raise RuntimeError(f"Failed after {max_tries} attempts. Last error: {last}")

def esearch_ids(term: str, tool: str = "briareus_sra_sizes", email: str = "", api_key: str = "") -> List[str]:
    # POST avoids a huge URL
    data = {
        "db": "sra",
        "term": term,
        "retmode": "json",
        "retmax": "100000",
        "tool": tool,
    }
    if email:
        data["email"] = email
    if api_key:
        data["api_key"] = api_key

    r = requests_with_retry("POST", ESEARCH, data=data)
    j = r.json()
    return j.get("esearchresult", {}).get("idlist", []) or []

def efetch_runinfo(idlist: List[str], tool: str = "briareus_sra_sizes", email: str = "", api_key: str = "") -> str:
    # efetch accepts comma-separated ids
    params = {
        "db": "sra",
        "id": ",".join(idlist),
        "rettype": "runinfo",
        "retmode": "text",
        "tool": tool,
    }
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    r = requests_with_retry("GET", EFETCH, params=params)
    return r.text

def parse_runinfo(csv_text: str) -> Tuple[List[str], List[Dict[str, str]]]:
    lines = [ln for ln in csv_text.splitlines() if ln.strip()]
    if len(lines) < 2:
        return [], []
    reader = csv.DictReader(lines)
    header = reader.fieldnames or []
    rows = [row for row in reader]
    return header, rows

def pick_size_column(header: List[str]) -> str:
    if not header:
        return ""
    # runinfo usually has size_MB
    for c in ("size_MB", "Size_MB", "SIZE_MB"):
        if c in header:
            return c
    # fallback: any column containing "size" and "mb"
    for h in header:
        hl = h.lower()
        if "size" in hl and "mb" in hl:
            return h
    return ""

def to_float(x: str) -> float:
    s = ("" if x is None else str(x)).strip()
    if not s:
        return float("nan")
    s = s.replace(",", ".")
    try:
        return float(s)
    except ValueError:
        return float("nan")

def main():
    ap = argparse.ArgumentParser(description="Generates a CSV with the estimated size (GB) of Runs (SRR/ERR/DRR) via NCBI E-utilities (runinfo).")
    ap.add_argument("--list", required=True, help="File with 1 Run per line (SRR/ERR/DRR).")
    ap.add_argument("-o", "--out", required=True, help="Output CSV.")
    ap.add_argument("--chunk", type=int, default=50, help="Runs per query chunk (default: 50).")
    ap.add_argument("--sleep", type=float, default=0.34, help="Pause between chunks (s).")
    ap.add_argument("--gib", action="store_true", help="Use GiB (1024^3) instead of GB (10^9).")
    ap.add_argument("--email", default="", help="(Optional) Email for NCBI (good practice).")
    ap.add_argument("--api-key", default="", help="(Optional) NCBI API key for higher throughput.")
    args = ap.parse_args()

    accs = read_accessions(args.list)
    if not accs:
        print("ERROR: empty list.", file=sys.stderr)
        sys.exit(1)

    sizes_gb: Dict[str, float] = {}
    missing: List[str] = []

    for block in chunk_list(accs, args.chunk):
        term = " OR ".join(block)

        try:
            ids = esearch_ids(term, email=args.email, api_key=args.api_key)
            if not ids:
                missing.extend([a for a in block if a not in sizes_gb])
                time.sleep(args.sleep)
                continue

            txt = efetch_runinfo(ids, email=args.email, api_key=args.api_key)
            header, rows = parse_runinfo(txt)
            if not rows:
                missing.extend([a for a in block if a not in sizes_gb])
                time.sleep(args.sleep)
                continue

            size_col = pick_size_column(header)
            if not size_col:
                print(f"ERROR: could not find a size column in RunInfo. Columns: {header}", file=sys.stderr)
                sys.exit(3)

            for row in rows:
                run = (row.get("Run") or "").strip().upper()
                if not run:
                    continue
                mb = to_float(row.get(size_col, ""))
                if mb != mb:  # NaN
                    continue
                bytes_ = mb * 1_000_000.0
                denom = (1024.0 ** 3) if args.gib else 1_000_000_000.0
                sizes_gb[run] = bytes_ / denom

        except Exception as e:
            print(f"ERROR querying chunk (n={len(block)}): {e}", file=sys.stderr)
            missing.extend([a for a in block if a not in sizes_gb])

        time.sleep(args.sleep)

    # mark NA for the ones that didn't come back
    for a in accs:
        if a not in sizes_gb:
            missing.append(a)

    total = 0.0
    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Run", "size_GB"])
        for a in accs:
            gb = sizes_gb.get(a, None)
            if gb is None:
                w.writerow([a, "NA"])
            else:
                total += gb
                w.writerow([a, f"{gb:.3f}"])
        w.writerow(["TOTAL", f"{total:.3f}"])

    if missing:
        # unique count
        uniq = []
        seen = set()
        for m in missing:
            if m not in seen:
                seen.add(m)
                uniq.append(m)
        print(f"WARNING: {len(uniq)} accessions without size (NA).", file=sys.stderr)

if __name__ == "__main__":
    main()
