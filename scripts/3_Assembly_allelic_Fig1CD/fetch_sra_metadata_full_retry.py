#!/usr/bin/env python3
import os
import sys
import csv
import time
import random
import argparse
import requests
import xml.etree.ElementTree as ET
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
FIELDS = [
    "Run", "BioSample", "BioProject", "Organism",
    "LibraryLayout", "Spots", "Bases", "Size_Bytes",
    "Platform", "Model"
]


def build_session():
    session = requests.Session()

    retry = Retry(
        total=5,
        connect=5,
        read=5,
        backoff_factor=1.0,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET"]),
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update({
        "User-Agent": "fetch_sra_metadata_full_retry/1.0",
        "Accept": "application/xml,text/xml;q=0.9,*/*;q=0.8",
    })
    return session


def parse_sra_xml(xml_text, sra_id):
    try:
        root = ET.fromstring(xml_text)
    except Exception as e:
        return None, f"Failed to parse XML: {e}"

    exp = None
    for pkg in root.iter("EXPERIMENT_PACKAGE"):
        exp = pkg
        break
    if exp is None:
        return None, "Could not find EXPERIMENT_PACKAGE"

    run = exp.find(".//RUN")
    if run is None:
        return None, "Could not find RUN"

    run_accession = run.attrib.get("accession", sra_id)
    spots = run.attrib.get("total_spots", "")
    bases = run.attrib.get("total_bases", "")
    size = run.attrib.get("size", "")

    biosample_acc = ""
    organism = ""

    sample_elem = exp.find(".//SAMPLE")
    if sample_elem is not None:
        biosample_acc = sample_elem.attrib.get("accession", "")

        sample_name = sample_elem.find("SAMPLE_NAME")
        if sample_name is not None:
            organism = (sample_name.findtext("SCIENTIFIC_NAME", "") or "").strip()

        if not organism:
            organism = (sample_elem.findtext("DESCRIPTION/TITLE", "") or "").strip()

    if not organism:
        for org in exp.iter("Organism"):
            txt = (org.text or "").strip()
            if txt:
                organism = txt
                break

    bioproject = ""
    study = exp.find(".//STUDY")
    if study is not None:
        bioproject = study.attrib.get("accession", "")

    platform = exp.find(".//PLATFORM")
    instrument = ""
    model = ""
    if platform is not None:
        for child in platform:
            model = child.findtext("INSTRUMENT_MODEL", "") or ""
            instrument = child.tag
            break

    library_layout = "SINGLE"
    layout_elem = exp.find(".//LIBRARY_LAYOUT")
    if layout_elem is not None and layout_elem.find("PAIRED") is not None:
        library_layout = "PAIRED"

    meta = {
        "Run": run_accession,
        "BioSample": biosample_acc,
        "BioProject": bioproject,
        "Organism": organism,
        "LibraryLayout": library_layout,
        "Spots": spots,
        "Bases": bases,
        "Size_Bytes": size,
        "Platform": instrument,
        "Model": model,
    }
    return meta, None


def fetch_once(session, sra_id, timeout=30, email=None, api_key=None):
    params = {
        "db": "sra",
        "id": sra_id,
        "retmode": "xml",
    }
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    try:
        response = session.get(EFETCH, params=params, timeout=timeout)
    except requests.RequestException as e:
        return None, f"Network error: {e}"

    if response.status_code != 200:
        snippet = (response.text or "").strip().replace("\n", " ")[:200]
        return None, f"HTTP {response.status_code}" + (f" | {snippet}" if snippet else "")

    return parse_sra_xml(response.text, sra_id)


def fetch_with_retries(session, sra_id, attempts, timeout, retry_wait, email, api_key):
    last_err = None
    for attempt in range(1, attempts + 1):
        meta, err = fetch_once(
            session=session,
            sra_id=sra_id,
            timeout=timeout,
            email=email,
            api_key=api_key,
        )
        if meta is not None:
            if attempt > 1:
                print(f"[OK] {sra_id} recovered on attempt {attempt}")
            return meta, None

        last_err = err or "Unknown error"
        print(f"[WARNING] {sra_id} failed on attempt {attempt}/{attempts}: {last_err}")
        if attempt < attempts:
            wait = retry_wait * (2 ** (attempt - 1)) + random.uniform(0, 0.6)
            print(f"[INFO] Waiting {wait:.2f}s before retrying {sra_id}...")
            time.sleep(wait)

    return None, last_err


def write_csv(path, rows):
    ordered_rows = sorted(rows, key=lambda x: x["_order"])
    with open(path, "w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=FIELDS)
        writer.writeheader()
        for row in ordered_rows:
            clean = {k: row.get(k, "") for k in FIELDS}
            writer.writerow(clean)


def write_list(path, items):
    with open(path, "w", encoding="utf-8") as out:
        for item in items:
            out.write(f"{item}\n")


def load_ids(path):
    seen = set()
    ordered = []
    with open(path, encoding="utf-8") as handle:
        for raw in handle:
            sra_id = raw.strip()
            if not sra_id:
                continue
            if sra_id in seen:
                continue
            seen.add(sra_id)
            ordered.append(sra_id)
    return ordered


def main():
    parser = argparse.ArgumentParser(
        description="Fetches SRA metadata in XML with multiple retry rounds for transient NCBI failures."
    )
    parser.add_argument("lista_ids", help="TXT file with one SRA per line")
    parser.add_argument("out_csv", help="Output CSV")
    parser.add_argument("--rounds", type=int, default=6,
                        help="Number of full rounds over pending IDs (default: 6)")
    parser.add_argument("--attempts-per-round", type=int, default=3,
                        help="Attempts per ID within each round (default: 3)")
    parser.add_argument("--sleep", type=float, default=0.34,
                        help="Base pause between IDs to respect NCBI (default: 0.34)")
    parser.add_argument("--retry-wait", type=float, default=1.5,
                        help="Base pause between retries of the same ID (default: 1.5)")
    parser.add_argument("--timeout", type=int, default=30,
                        help="Request timeout in seconds (default: 30)")
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL", ""),
                        help="Email to send to NCBI (or use the NCBI_EMAIL environment variable)")
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY", ""),
                        help="NCBI API key (or use the NCBI_API_KEY environment variable)")
    args = parser.parse_args()

    ids = load_ids(args.lista_ids)
    total = len(ids)
    print(f"[INFO] Total unique IDs: {total}")
    print(f"[INFO] Rounds: {args.rounds} | Attempts per round: {args.attempts_per_round}")

    session = build_session()

    results = {}
    order_map = {sra_id: idx for idx, sra_id in enumerate(ids)}
    pending = ids[:]

    failed_txt = args.out_csv + ".failed.txt"
    partial_csv = args.out_csv + ".partial.csv"

    for round_idx in range(1, args.rounds + 1):
        if not pending:
            break

        print(f"\n[INFO] ===== Round {round_idx}/{args.rounds} | pending: {len(pending)} =====")
        next_pending = []

        for pos, sra_id in enumerate(pending, 1):
            print(f"[{pos}/{len(pending)} | round {round_idx}] Fetching {sra_id}...")
            meta, err = fetch_with_retries(
                session=session,
                sra_id=sra_id,
                attempts=args.attempts_per_round,
                timeout=args.timeout,
                retry_wait=args.retry_wait,
                email=args.email,
                api_key=args.api_key,
            )

            if meta is not None:
                meta["_order"] = order_map[sra_id]
                results[sra_id] = meta
            else:
                print(f"[WARNING] Keeping {sra_id} for the next round: {err}")
                next_pending.append(sra_id)

            write_csv(partial_csv, list(results.values()))
            write_list(failed_txt, next_pending)
            time.sleep(args.sleep)

        pending = next_pending

        print(f"[INFO] End of round {round_idx}: accumulated successes = {len(results)} | pending = {len(pending)}")

        if pending and round_idx < args.rounds:
            cooloff = min(15, args.retry_wait * round_idx)
            print(f"[INFO] Waiting {cooloff:.2f}s before the next round...")
            time.sleep(cooloff)

    write_csv(args.out_csv, list(results.values()))
    write_list(failed_txt, pending)

    print(f"\n[OK] File written: {args.out_csv}")
    print(f"[OK] Rows: {len(results)} / {total}")
    print(f"[OK] Partial/checkpoint: {partial_csv}")
    print(f"[OK] Final pending: {failed_txt}")

    if pending:
        print("[ATTENTION] Some IDs still failed after all rounds.")
        print("[ATTENTION] Re-run using only the .failed.txt file, or increase --rounds and/or --attempts-per-round.")
        sys.exit(2)


if __name__ == "__main__":
    main()
