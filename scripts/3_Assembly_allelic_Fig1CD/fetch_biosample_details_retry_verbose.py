#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fetch_biosample_details_retry_verbose.py
--------------------------------------
Version with:
  - detailed progress in the terminal
  - HTTP retries with attempt logging
  - multiple rounds to reprocess only the failures
  - failure/success summary files
  - preserved local cache

Keeps the main logic of the original script: reads a CSV with Run and BioSample
(SRS... or SAMN...) and generates one TXT per row in the format:

    <SRA>_<BIOSAMPLE>.txt
"""

import argparse
import csv
import json
import os
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import xml.etree.ElementTree as ET

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
DEFAULT_TIMEOUT = 60


@dataclass
class Entry:
    run: str
    sample_field: str
    rownum: int


def _clean(s: str) -> str:
    return re.sub(r"\s+", " ", (s or "").strip())


def _safe_name(s: str, max_len: int = 80) -> str:
    return re.sub(r"\W+", "_", _clean(s))[:max_len] or "UNKNOWN"


def _print(msg: str, flush: bool = True) -> None:
    print(msg, flush=flush)


def _http_get(
    url: str,
    params: dict,
    timeout: int = DEFAULT_TIMEOUT,
    retries: int = 4,
    retry_wait: float = 1.5,
    quiet: bool = False,
    label: str = "request",
) -> str:
    last_err = None
    for i in range(1, retries + 1):
        try:
            if not quiet:
                _print(f"    [HTTP] {label} attempt {i}/{retries}")
            r = requests.get(url, params=params, timeout=timeout)
            r.raise_for_status()
            if not quiet and i > 1:
                _print(f"    [HTTP] {label} recovered on attempt {i}/{retries}")
            return r.text
        except Exception as e:
            last_err = e
            if not quiet:
                _print(f"    [HTTP-ERROR] {label} attempt {i}/{retries}: {e}")
            if i < retries:
                time.sleep(retry_wait * i)
    raise RuntimeError(f"Failed to download {url} after {retries} attempts. Last error: {last_err}")


def esearch_biosample_id(
    term: str,
    email: Optional[str],
    api_key: Optional[str],
    timeout: int,
    http_retries: int,
    retry_wait: float,
    quiet_http: bool,
) -> Optional[str]:
    params = {
        "db": "biosample",
        "term": term,
        "retmax": 5,
        "retmode": "xml",
    }
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    xml = _http_get(
        f"{EUTILS}/esearch.fcgi",
        params=params,
        timeout=timeout,
        retries=http_retries,
        retry_wait=retry_wait,
        quiet=quiet_http,
        label=f"esearch term={term}",
    )
    root = ET.fromstring(xml)
    ids = [el.text for el in root.findall(".//IdList/Id") if el.text]
    return ids[0] if ids else None


def efetch_biosample_xml_by_uid(
    uid: str,
    email: Optional[str],
    api_key: Optional[str],
    timeout: int,
    http_retries: int,
    retry_wait: float,
    quiet_http: bool,
) -> str:
    params = {
        "db": "biosample",
        "id": uid,
        "retmode": "xml",
    }
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    return _http_get(
        f"{EUTILS}/efetch.fcgi",
        params=params,
        timeout=timeout,
        retries=http_retries,
        retry_wait=retry_wait,
        quiet=quiet_http,
        label=f"efetch uid={uid}",
    )


def parse_biosample_xml(xml_text: str) -> Tuple[str, Dict[str, str], Dict[str, str]]:
    root = ET.fromstring(xml_text)

    bs = root.find(".//BioSample")
    if bs is None:
        raise ValueError("XML does not contain the expected <BioSample> node.")

    accession = _clean(bs.attrib.get("accession") or "")
    header: Dict[str, str] = {}

    title_el = bs.find("./Description/Title")
    if title_el is not None and title_el.text:
        header["title"] = _clean(title_el.text)

    org_el = bs.find("./Description/Organism")
    if org_el is not None:
        header["organism"] = _clean(org_el.attrib.get("taxonomy_name") or org_el.attrib.get("Organism") or "")
        taxid = org_el.attrib.get("taxonomy_id")
        if taxid:
            header["taxonomy_id"] = _clean(taxid)

    pkg_el = bs.find("./Package")
    if pkg_el is not None and pkg_el.text:
        header["package"] = _clean(pkg_el.text)

    for id_el in bs.findall(".//Ids/Id"):
        db = _clean(id_el.attrib.get("db") or "")
        val = _clean(id_el.text or "")
        if db and val:
            header[f"id_{db.lower()}"] = val

    owner_el = bs.find("./Owner/Name")
    if owner_el is not None:
        name = _clean(owner_el.text or "")
        if name:
            header["owner"] = name

    attrs: Dict[str, str] = {}
    for a in bs.findall(".//Attributes/Attribute"):
        key = _clean(a.attrib.get("attribute_name") or a.attrib.get("display_name") or "")
        val = _clean(a.text or "")
        if key:
            if key in attrs and val:
                if val not in attrs[key]:
                    attrs[key] = f"{attrs[key]} | {val}"
            else:
                attrs[key] = val

    if not accession:
        accession = "UNKNOWN_BIOSAMPLE"

    return accession, header, attrs


def load_cache_index(cache_dir: Path) -> dict:
    idx_path = cache_dir / "cache_index.json"
    if idx_path.exists():
        try:
            return json.loads(idx_path.read_text(encoding="utf-8"))
        except Exception:
            return {}
    return {}


def save_cache_index(cache_dir: Path, idx: dict) -> None:
    (cache_dir / "cache_index.json").write_text(
        json.dumps(idx, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )


def dump_txt(run: str, biosample_acc: str, header: Dict[str, str], attrs: Dict[str, str]) -> str:
    lines: List[str] = []
    lines.append(f"Run: {run}")
    lines.append(f"BioSample: {biosample_acc}")
    lines.append("")

    if header:
        lines.append("== HEADER ==")
        for k in sorted(header.keys()):
            lines.append(f"{k}: {header[k]}")
        lines.append("")

    lines.append("== ATTRIBUTES ==")
    if not attrs:
        lines.append("(no attributes found)")
    else:
        for k in sorted(attrs.keys(), key=lambda x: x.lower()):
            lines.append(f"{k}: {attrs[k]}")
    lines.append("")
    return "\n".join(lines)


def resolve_to_biosample_accession(
    sample_field: str,
    email: Optional[str],
    api_key: Optional[str],
    cache_index: dict,
    cache_dir: Path,
    sleep_s: float,
    timeout: int,
    http_retries: int,
    retry_wait: float,
    quiet_http: bool,
) -> Tuple[str, str, str]:
    s = _clean(sample_field)
    if not s:
        raise ValueError("Empty BioSample field in the CSV.")

    if re.match(r"^SAM[END]?\d+", s, re.IGNORECASE):
        acc = s
        cache_key = acc.upper()
        cached = cache_index.get(cache_key)
        if cached:
            xml_path = cache_dir / cached
            if xml_path.exists():
                return acc, xml_path.read_text(encoding="utf-8"), "cache"

        uid = esearch_biosample_id(acc, email, api_key, timeout, http_retries, retry_wait, quiet_http)
        if uid is None:
            raise RuntimeError(f"Could not resolve BioSample UID for accession {acc}")
        xml = efetch_biosample_xml_by_uid(uid, email, api_key, timeout, http_retries, retry_wait, quiet_http)
        time.sleep(sleep_s)
        fn = f"{cache_key}.xml"
        (cache_dir / fn).write_text(xml, encoding="utf-8")
        cache_index[cache_key] = fn
        return acc, xml, "download"

    if re.match(r"^SRS\d+", s, re.IGNORECASE):
        cache_key = s.upper()
        cached = cache_index.get(cache_key)
        if cached:
            xml_path = cache_dir / cached
            if xml_path.exists():
                xml = xml_path.read_text(encoding="utf-8")
                acc, _, _ = parse_biosample_xml(xml)
                return acc, xml, "cache"

        uid = esearch_biosample_id(s, email, api_key, timeout, http_retries, retry_wait, quiet_http)
        if uid is None:
            uid = esearch_biosample_id(f"{s}[Accession]", email, api_key, timeout, http_retries, retry_wait, quiet_http)
        if uid is None:
            raise RuntimeError(f"Could not find a BioSample for {s} (SRS).")

        xml = efetch_biosample_xml_by_uid(uid, email, api_key, timeout, http_retries, retry_wait, quiet_http)
        time.sleep(sleep_s)
        acc, _, _ = parse_biosample_xml(xml)

        fn = f"{cache_key}.xml"
        (cache_dir / fn).write_text(xml, encoding="utf-8")
        cache_index[cache_key] = fn
        cache_index.setdefault(acc.upper(), fn)
        return acc, xml, "download"

    uid = esearch_biosample_id(s, email, api_key, timeout, http_retries, retry_wait, quiet_http)
    if uid is None:
        raise RuntimeError(f"Could not resolve BioSample from: {s}")
    xml = efetch_biosample_xml_by_uid(uid, email, api_key, timeout, http_retries, retry_wait, quiet_http)
    time.sleep(sleep_s)
    acc, _, _ = parse_biosample_xml(xml)
    return acc, xml, "download"


def read_entries(in_csv: Path, col_run: str, col_biosample: str) -> List[Entry]:
    entries: List[Entry] = []
    with in_csv.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or col_run not in reader.fieldnames or col_biosample not in reader.fieldnames:
            raise SystemExit(
                f"CSV does not have the expected columns. Found: {reader.fieldnames}. Expected: {col_run} and {col_biosample}."
            )

        for rownum, row in enumerate(reader, start=2):
            run = _clean(row.get(col_run, ""))
            sample_field = _clean(row.get(col_biosample, ""))
            if run and sample_field:
                entries.append(Entry(run=run, sample_field=sample_field, rownum=rownum))
    return entries


def write_summary_files(out_dir: Path, prefix: str, failures: List[Tuple[Entry, str]], successes: List[Tuple[Entry, str]]) -> None:
    failed_txt = out_dir / f"{prefix}.failed.txt"
    failed_tsv = out_dir / f"{prefix}.failed.tsv"
    success_tsv = out_dir / f"{prefix}.success.tsv"

    failed_txt.write_text(
        "\n".join(entry.run for entry, _ in failures) + ("\n" if failures else ""),
        encoding="utf-8",
    )

    with failed_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Run", "BioSample_input", "CSV_row", "Error"])
        for entry, err in failures:
            w.writerow([entry.run, entry.sample_field, entry.rownum, err])

    with success_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Run", "BioSample_input", "CSV_row", "OutputFile"])
        for entry, outfile in successes:
            w.writerow([entry.run, entry.sample_field, entry.rownum, outfile])


def process_entry(
    entry: Entry,
    out_dir: Path,
    cache_dir: Path,
    cache_index: dict,
    args,
) -> Tuple[bool, str, Optional[str]]:
    biosample_acc, xml, origin = resolve_to_biosample_accession(
        entry.sample_field,
        email=args.email,
        api_key=args.api_key,
        cache_index=cache_index,
        cache_dir=cache_dir,
        sleep_s=args.sleep,
        timeout=args.timeout,
        http_retries=args.http_retries,
        retry_wait=args.retry_wait,
        quiet_http=args.quiet_http,
    )
    acc, header, attrs = parse_biosample_xml(xml)
    if acc and biosample_acc.upper() != acc.upper():
        biosample_acc = acc

    out_path = out_dir / f"{entry.run}_{biosample_acc}.txt"
    if out_path.exists() and not args.overwrite:
        return True, f"already existed ({out_path.name})", str(out_path)

    txt = dump_txt(entry.run, biosample_acc, header, attrs)
    out_path.write_text(txt, encoding="utf-8")
    return True, f"ok via {origin}", str(out_path)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True, help="Input CSV")
    ap.add_argument("--out", required=True, help="Output directory for the .txt files")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL"), help="Email recommended by NCBI")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"), help="NCBI API KEY (optional)")
    ap.add_argument("--sleep", type=float, default=0.34, help="Pause between requests")
    ap.add_argument("--timeout", type=int, default=DEFAULT_TIMEOUT, help="HTTP timeout in seconds")
    ap.add_argument("--http-retries", type=int, default=4, help="Attempts per HTTP request")
    ap.add_argument("--retry-wait", type=float, default=1.5, help="Backoff base between HTTP attempts")
    ap.add_argument("--rounds", type=int, default=4, help="Extra rounds to reprocess only failures")
    ap.add_argument("--round-wait", type=float, default=3.0, help="Wait between reprocessing rounds")
    ap.add_argument("--col-run", default="Run", help="Name of the Run column in the CSV")
    ap.add_argument("--col-biosample", default="BioSample", help="Name of the BioSample column in the CSV")
    ap.add_argument("--overwrite", action="store_true", help="Overwrite existing TXT")
    ap.add_argument("--quiet-http", action="store_true", help="Hide detailed HTTP logs")
    args = ap.parse_args()

    in_csv = Path(args.csv)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    prefix = in_csv.stem
    cache_dir = out_dir / "_biosample_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_index = load_cache_index(cache_dir)

    entries = read_entries(in_csv, args.col_run, args.col_biosample)
    total = len(entries)
    if total == 0:
        _print("[WARNING] No valid rows found in the CSV.")
        return

    _print(f"[INFO] CSV: {in_csv}")
    _print(f"[INFO] Total valid entries: {total}")
    _print(f"[INFO] Output directory: {out_dir}")
    _print(f"[INFO] Max rounds: {args.rounds}")
    _print(f"[INFO] HTTP retries per call: {args.http_retries}")

    pending: List[Entry] = entries[:]
    successes: List[Tuple[Entry, str]] = []
    final_failures: List[Tuple[Entry, str]] = []
    seen_success = set()

    start_all = time.time()

    for round_idx in range(1, args.rounds + 1):
        if not pending:
            break

        _print("")
        _print(f"========== ROUND {round_idx}/{args.rounds} | pending: {len(pending)} ==========")

        next_pending: List[Entry] = []
        round_failures: List[Tuple[Entry, str]] = []
        round_start = time.time()

        for i, entry in enumerate(pending, start=1):
            header = f"[R{round_idx}/{args.rounds}][{i}/{len(pending)}][global {len(successes)+1}/{total}]"
            _print(f"{header} Run={entry.run} BioSample={entry.sample_field}")
            try:
                ok, msg, outfile = process_entry(entry, out_dir, cache_dir, cache_index, args)
                if ok:
                    _print(f"    [OK] {msg}")
                    if entry.run not in seen_success:
                        successes.append((entry, outfile or ""))
                        seen_success.add(entry.run)
                else:
                    _print(f"    [FAILURE] {msg}")
                    next_pending.append(entry)
                    round_failures.append((entry, msg))
            except Exception as e:
                err = str(e)
                _print(f"    [ERROR] {err}")

                biosample_acc = _safe_name(entry.sample_field, 40)
                err_path = out_dir / f"{entry.run}_{biosample_acc}.txt"
                err_txt = (
                    f"Run: {entry.run}\n"
                    f"BioSample_input: {entry.sample_field}\n"
                    f"CSV_row: {entry.rownum}\n\n"
                    f"ERROR while fetching/parsing BioSample: {err}\n"
                )
                if args.overwrite or not err_path.exists():
                    err_path.write_text(err_txt, encoding="utf-8")

                next_pending.append(entry)
                round_failures.append((entry, err))

            save_cache_index(cache_dir, cache_index)

        elapsed = time.time() - round_start
        _print(f"[ROUND SUMMARY] accumulated success: {len(successes)}/{total} | failures this round: {len(round_failures)} | time: {elapsed:.1f}s")

        if not next_pending:
            pending = []
            break

        pending = next_pending
        final_failures = round_failures

        if round_idx < args.rounds:
            _print(f"[INFO] Waiting {args.round_wait:.1f}s before the next round...\n")
            time.sleep(args.round_wait)

    total_elapsed = time.time() - start_all
    if pending:
        pending_set = {(e.run, e.sample_field, e.rownum) for e in pending}
        final_failures = [item for item in final_failures if (item[0].run, item[0].sample_field, item[0].rownum) in pending_set]
    else:
        final_failures = []

    write_summary_files(out_dir, prefix, final_failures, successes)
    save_cache_index(cache_dir, cache_index)

    _print("")
    _print("========== FINAL SUMMARY ==========")
    _print(f"[OK] Valid entries in the CSV: {total}")
    _print(f"[OK] Successes: {len(successes)}")
    _print(f"[OK] Final failures: {len(final_failures)}")
    _print(f"[OK] Total time: {total_elapsed:.1f}s")
    _print(f"[OK] TXT files generated in: {out_dir}")
    _print(f"[OK] Failure list: {out_dir / (prefix + '.failed.txt')}")
    _print(f"[OK] Failure TSV: {out_dir / (prefix + '.failed.tsv')}")
    _print(f"[OK] Success TSV: {out_dir / (prefix + '.success.tsv')}")

    if final_failures:
        sys.exit(2)


if __name__ == "__main__":
    main()
