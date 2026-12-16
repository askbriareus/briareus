#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sra_prefetch_only_email_live.py

Downloads .sra files from a list of accessions (SRR/ERR/DRR, or SRP/SRX/SRS which will be expanded)
using 'prefetch', without generating FASTQ.

Improvements:
- Can ask for / accept the user's email to identify HTTP calls to NCBI during the expansion step.
- Also accepts --tool and --api-key for the HTTP requests.
- Fixes handling of --prefetch-max-size, preserving values such as 100G.
- Keeps per-run logs.
- Shows real-time progress on screen from prefetch (including lines/progress emitted with \r),
  plus [START]/[OK]/[ERROR] and a global progress bar.
"""

import argparse
import csv
import os
import ssl
import subprocess
import sys
import time
import shutil
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from threading import Lock

# --- HTTP helper (to expand SRP/SRX/SRS via RunInfo) ---
SSL_CTX = ssl.create_default_context()
SSL_CTX.check_hostname = False
SSL_CTX.verify_mode = ssl.CERT_NONE

PRINT_LOCK = Lock()


def safe_print(msg="", *, flush=True, file=sys.stdout):
    with PRINT_LOCK:
        print(msg, file=file, flush=flush)


class StateTracker:
    def __init__(self, total):
        self.total = total
        self.running = set()
        self.ok = set()
        self.err = set()
        self.lock = Lock()

    def start(self, run_id):
        with self.lock:
            self.running.add(run_id)
            running_n = len(self.running)
            ok_n = len(self.ok)
            err_n = len(self.err)
            done = ok_n + err_n
            pend = max(0, self.total - done - running_n)
        safe_print(f"[START] {run_id} | running={running_n} pending={pend} ok={ok_n} error={err_n}")

    def finish(self, run_id, ok):
        with self.lock:
            self.running.discard(run_id)
            if ok:
                self.ok.add(run_id)
            else:
                self.err.add(run_id)
            running_n = len(self.running)
            ok_n = len(self.ok)
            err_n = len(self.err)
            done = ok_n + err_n
            pend = max(0, self.total - done - running_n)
        safe_print(
            f"[{'OK' if ok else 'ERROR'}] {run_id} | running={running_n} pending={pend} ok={ok_n} error={err_n}"
        )


def build_http_headers(email=None, tool="sra_prefetch_only"):
    ua_bits = [tool or "sra_prefetch_only"]
    if email:
        ua_bits.append(f"contact:{email}")
    return {
        "User-Agent": " | ".join(ua_bits),
        "Accept": "text/csv,text/plain;q=0.9,*/*;q=0.8",
    }


def http_get(url, tries=3, pause=0.7, headers=None):
    last = None
    headers = headers or {}
    for _ in range(tries):
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, context=SSL_CTX, timeout=90) as r:
                return r.read().decode("utf-8", errors="replace")
        except Exception as e:
            last = e
            time.sleep(pause)
    raise RuntimeError(f"HTTP GET failed: {url}\n{last}")


# --- utils ---
def run(cmd, capture=True):
    return subprocess.run(
        cmd,
        shell=isinstance(cmd, str),
        text=True,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.PIPE if capture else None,
    )


def which(x):
    return shutil.which(x) is not None


def ensure_tools():
    if not which("prefetch"):
        print("Error: 'prefetch' not found. Install sra-tools.", file=sys.stderr)
        sys.exit(1)


def die(msg):
    print(f"Error: {msg}", file=sys.stderr)
    sys.exit(1)


# --- input ---
def read_list(path):
    accs = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                accs.append(s)
    return accs


def expand_one_to_runs(acc, email=None, tool="sra_prefetch_only", api_key=None):
    acc = acc.strip()
    if not acc:
        return []
    if acc.startswith(("SRR", "ERR", "DRR")):
        return [acc]

    try:
        params = {"acc": acc, "limit": "0"}
        if tool:
            params["tool"] = tool
        if email:
            params["email"] = email
        if api_key:
            params["api_key"] = api_key

        url = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?" + urllib.parse.urlencode(params)
        txt = http_get(url, headers=build_http_headers(email=email, tool=tool))
        rows = list(csv.reader(txt.splitlines()))
        if rows:
            header = rows[0]
            if "Run" in header:
                ridx = header.index("Run")
                out = []
                for r in rows[1:]:
                    if ridx < len(r):
                        rid = (r[ridx] or "").strip()
                        if rid.startswith(("SRR", "ERR", "DRR")):
                            out.append(rid)
                seen, uniq = set(), []
                for rr in out:
                    if rr not in seen:
                        seen.add(rr)
                        uniq.append(rr)
                return uniq
    except Exception:
        pass
    return []


def gather_runs_from_list(path, expand=True, email=None, tool="sra_prefetch_only", api_key=None):
    accs = read_list(path)
    if not accs:
        die("Empty list.")
    if not expand:
        return accs

    all_runs = []
    for a in accs:
        rs = expand_one_to_runs(a, email=email, tool=tool, api_key=api_key)
        if not rs:
            if a.startswith(("SRR", "ERR", "DRR")):
                rs = [a]
            else:
                safe_print(f"[warning] could not resolve '{a}' to runs; skipping", file=sys.stderr)
                rs = []
        all_runs.extend(rs)

    seen, uniq = set(), []
    for r in all_runs:
        if r not in seen:
            seen.add(r)
            uniq.append(r)
    if not uniq:
        die("After expansion, no run was found.")
    return uniq


def build_prefetch_cmd(run_id: str, out_root: Path, max_size):
    cmd = ["prefetch", "-O", str(out_root)]
    if max_size is not None:
        ms = str(max_size).strip()
        if ms:
            cmd += ["--max-size", ms]
    cmd += [run_id]
    return cmd


# --- simple progress bar ---
class Progress:
    def __init__(self, total):
        self.total = total
        self.done_ok = 0
        self.done_err = 0
        self.lock = Lock()

    def update(self, ok: bool, last_id: str):
        with self.lock:
            if ok:
                self.done_ok += 1
            else:
                self.done_err += 1
            done = self.done_ok + self.done_err
            frac = done / self.total if self.total else 1.0
            bar_w = 30
            fill = int(frac * bar_w)
            bar = "[" + "#" * fill + "-" * (bar_w - fill) + "]"
            pct = f"{frac*100:5.1f}%"
            status = "ok" if ok else "error"
        safe_print(f"{bar}  {pct}  ({done}/{self.total})  {last_id} {status}")


def stream_prefetch(cmd, run_id, log_fh, show_progress=True):
    """
    Runs prefetch and tees the combined output to:
    - the run's log file
    - the screen (when show_progress=True)

    Treats both \n and \r as delimiters, in order to capture progress updates.
    """
    p = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        bufsize=0,
        text=False,
    )

    fragments = []
    last_printed = None

    def flush_fragment(force=False):
        nonlocal fragments, last_printed
        if not fragments:
            return
        raw = b"".join(fragments)
        fragments = []
        txt = raw.decode("utf-8", errors="replace").strip()
        if not txt:
            return
        if show_progress:
            if force or txt != last_printed:
                safe_print(f"[{run_id}] {txt}")
                last_printed = txt

    while True:
        chunk = p.stdout.read(1)
        if not chunk:
            break
        log_fh.buffer.write(chunk)
        log_fh.flush()
        if chunk in (b"\n", b"\r"):
            flush_fragment()
        else:
            fragments.append(chunk)

    flush_fragment(force=True)
    rc = p.wait()
    return rc


# --- worker ---
def process_run(run_id: str, outdir: Path, sracache: Path, max_size, show_prefetch_progress=True):
    run_dir = outdir / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    log_path = run_dir / f"{run_id}.prefetch.log"

    cmd = build_prefetch_cmd(run_id, sracache, max_size)

    with open(log_path, "w", encoding="utf-8") as lg:
        lg.write(f"RUN: {run_id}\n")
        lg.write("CMD: " + " ".join(cmd) + "\n")
        lg.write("--- PREFETCH OUTPUT ---\n")
        lg.flush()

        rc = stream_prefetch(cmd, run_id, lg, show_progress=show_prefetch_progress)

        sra_path = sracache / run_id / f"{run_id}.sra"
        size_bytes = sra_path.stat().st_size if sra_path.exists() else 0

        lg.write("\n--- FINAL ---\n")
        lg.write(f"RC={rc}\n")
        lg.write(f"SRA: {sra_path} ({size_bytes/1024/1024/1024:.2f} GB)\n")

    ok = (rc == 0) and sra_path.exists() and size_bytes > 0
    return run_id, ok, str(sra_path), str(log_path)


def process_run_tracked(run_id: str, outdir: Path, sracache: Path, max_size, show_prefetch_progress, state):
    state.start(run_id)
    return process_run(run_id, outdir, sracache, max_size, show_prefetch_progress)


# --- CLI ---
def parse_args():
    ap = argparse.ArgumentParser(
        description="Downloads only .sra files from a list (SRR/ERR/DRR; SRP/SRX/SRS will be expanded)."
    )
    ap.add_argument("--list", required=True, help="Text file with accessions (one per line).")
    ap.add_argument("-o", "--outdir", required=True, help="Working/reports directory (per-run logs).")
    ap.add_argument("--sracache", required=True, help="Directory where .sra files will be saved (passed to prefetch -O).")
    ap.add_argument("--jobs", type=int, default=8, help="Number of parallel downloads (default 8).")
    ap.add_argument(
        "--prefetch-max-size",
        default="u",
        help="Size limit accepted by prefetch (e.g.: 100G). Use u for no limit (default).",
    )
    ap.add_argument(
        "--no-expand",
        action="store_true",
        help="Do not expand SRP/SRX/SRS; treat the list as SRR/ERR/DRR only.",
    )
    ap.add_argument("--limit", type=int, default=0, help="Process only the first N (debug).")
    ap.add_argument("--email", default=None, help="Email to identify HTTP calls to NCBI during the expansion step.")
    ap.add_argument("--tool", default="sra_prefetch_only", help="Tool name for HTTP identification (default: sra_prefetch_only).")
    ap.add_argument("--api-key", default=None, help="NCBI API key (optional; useful in scenarios with many HTTP requests).")
    ap.add_argument(
        "--no-ask-email",
        action="store_true",
        help="Do not interactively prompt for email when --email is not provided.",
    )
    ap.add_argument(
        "--quiet-prefetch",
        action="store_true",
        help="Do not mirror prefetch's output on screen; keep only per-run logs.",
    )
    return ap.parse_args()


def maybe_prompt_for_email(args):
    if args.email:
        return args.email.strip() or None
    if args.no_ask_email:
        return None
    if not sys.stdin.isatty():
        return None
    try:
        val = input("NCBI email for HTTP identification (press Enter to skip): ").strip()
        return val or None
    except EOFError:
        return None


def main():
    ensure_tools()
    args = parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sracache = Path(args.sracache)
    sracache.mkdir(parents=True, exist_ok=True)

    email = maybe_prompt_for_email(args)
    if email:
        safe_print(f"[info] using email in expansion HTTP requests: {email}")
    else:
        safe_print("[info] no email in expansion HTTP requests")

    runs = gather_runs_from_list(
        args.list,
        expand=(not args.no_expand),
        email=email,
        tool=args.tool,
        api_key=args.api_key,
    )

    if args.limit and args.limit > 0:
        runs = runs[:args.limit]

    safe_print(f"[info] runs: {len(runs)}")
    safe_print(f"[info] parallel jobs: {args.jobs}")
    if args.quiet_prefetch:
        safe_print("[info] detailed prefetch output: logs only")
    else:
        safe_print("[info] detailed prefetch output: visible on screen and in logs")
    safe_print(f"[queue] initial pending: {len(runs)}")

    prog = Progress(total=len(runs))
    state = StateTracker(total=len(runs))
    results = []

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futs = {}
        for rid in runs:
            fut = pool.submit(
                process_run_tracked,
                rid,
                outdir,
                sracache,
                args.prefetch_max_size,
                not args.quiet_prefetch,
                state,
            )
            futs[fut] = rid

        for f in as_completed(futs):
            rid = futs[f]
            try:
                rid2, ok, sra, log = f.result()
            except Exception as e:
                ok = False
                sra = ""
                log = str(outdir / rid / f"{rid}.prefetch.log")
                safe_print(f"[ERROR] exception in {rid}: {e}", file=sys.stderr)
                rid2 = rid
            state.finish(rid2, ok)
            safe_print(f"[{'OK' if ok else 'ERROR'}] {rid2} -> {sra if sra else '(no .sra)'}")
            prog.update(ok, rid2)
            results.append((rid2, ok))

    ok_list = [rid for rid, ok in results if ok]
    fail_list = [rid for rid, ok in results if not ok]
    (outdir / "ok_runs.txt").write_text("\n".join(ok_list) + ("\n" if ok_list else ""))
    (outdir / "failed_runs.txt").write_text("\n".join(fail_list) + ("\n" if fail_list else ""))

    safe_print(f"[summary] success: {len(ok_list)} | failures: {len(fail_list)}")
    safe_print(f"[lists] {outdir / 'ok_runs.txt'} ; {outdir / 'failed_runs.txt'}")


if __name__ == "__main__":
    main()
