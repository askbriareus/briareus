#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
check_prefetch_3_lists.py

Audits the downloads performed by sra_prefetch_only_email_live_fixed.py
and generates ONLY three lists:

    ready.list
    failed.list
    incomplete_or_not_done.list

Logic:
- READY:
    log ended with RC=0
    AND sracache_only/RUN/RUN.sra exists
    AND the .sra file has size > 0

- FAILED:
    log ended explicitly with RC other than 0
    OR log ended with RC=0 but the .sra is missing/empty

- INCOMPLETE_OR_NOT_DONE:
    no log exists
    OR the log exists but never reached RC=...
    (typical case: power outage in the middle of prefetch)

Example, in the folder:
    /media/askbraz/Triassic/Rattini_delta_SRAs

Just run:

    python check_prefetch_3_lists.py

Or supply different paths:

    python check_prefetch_3_lists.py \
        --list Rattini_delta_SRA.list \
        --reports _reports_prefetch \
        --sracache sracache_only
"""

import argparse
import re
from pathlib import Path


def read_list(path):
    runs = []
    seen = set()

    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            run = line.strip()

            if not run or run.startswith("#"):
                continue

            if run not in seen:
                seen.add(run)
                runs.append(run)

    return runs


def get_rc_from_log(log_path):
    """
    Returns:
        None -> log did not finish / has no RC
        int  -> the RC value found
    """
    if not log_path.exists():
        return None

    text = log_path.read_text(
        encoding="utf-8",
        errors="replace"
    )

    found = re.findall(
        r"(?m)^\s*RC\s*=\s*(-?\d+)\s*$",
        text
    )

    if not found:
        return None

    return int(found[-1])


def save_list(path, data):
    with open(path, "w", encoding="utf-8") as f:
        for item in data:
            f.write(item + "\n")


def main():

    parser = argparse.ArgumentParser(
        description="Generates lists of ready, failed, and incomplete/not-done SRAs."
    )

    parser.add_argument(
        "--list",
        default="Rattini_delta_SRA.list",
        help="Original list of RUNs"
    )

    parser.add_argument(
        "--reports",
        default="_reports_prefetch",
        help="Folder with the prefetch logs"
    )

    parser.add_argument(
        "--sracache",
        default="sracache_only",
        help="Folder where the .sra files are located"
    )

    parser.add_argument(
        "--outdir",
        default=".",
        help="Folder where the three lists will be saved"
    )

    args = parser.parse_args()

    original_list = Path(args.list)
    reports = Path(args.reports)
    sracache = Path(args.sracache)
    outdir = Path(args.outdir)

    if not original_list.exists():
        raise SystemExit(
            f"ERROR: list not found: {original_list}"
        )

    outdir.mkdir(parents=True, exist_ok=True)

    runs = read_list(original_list)

    ready = []
    failed = []
    incomplete = []

    total = len(runs)

    print(f"\nTotal RUNs in the list: {total}\n")

    for i, run in enumerate(runs, 1):

        log_path = reports / run / f"{run}.prefetch.log"
        sra_path = sracache / run / f"{run}.sra"

        log_exists = log_path.exists()

        sra_exists = False
        sra_size = 0

        if sra_path.exists():
            try:
                sra_size = sra_path.stat().st_size
                sra_exists = sra_size > 0
            except OSError:
                sra_exists = False

        # --------------------------------------------------------
        # NO LOG
        # --------------------------------------------------------
        if not log_exists:
            incomplete.append(run)
            status = "INCOMPLETE/NOT_DONE"

        else:
            rc = get_rc_from_log(log_path)

            # ----------------------------------------------------
            # LOG EXISTS BUT DID NOT FINISH
            # typical of a power outage
            # ----------------------------------------------------
            if rc is None:
                incomplete.append(run)
                status = "INCOMPLETE"

            # ----------------------------------------------------
            # PREFETCH RETURNED SUCCESS
            # ----------------------------------------------------
            elif rc == 0:

                if sra_exists:
                    ready.append(run)
                    status = "READY"

                else:
                    failed.append(run)
                    status = "FAILED"

            # ----------------------------------------------------
            # PREFETCH FINISHED WITH AN ERROR
            # ----------------------------------------------------
            else:
                failed.append(run)
                status = f"FAILED RC={rc}"

        print(
            f"[{i:4d}/{total}] "
            f"{run:<15} "
            f"{status}"
        )

    # ------------------------------------------------------------
    # SAVE
    # ------------------------------------------------------------

    ready_file = outdir / "ready.list"
    failed_file = outdir / "failed.list"
    incomplete_file = outdir / "incomplete_or_not_done.list"

    save_list(ready_file, ready)
    save_list(failed_file, failed)
    save_list(incomplete_file, incomplete)

    print("\n======================================")
    print("SUMMARY")
    print("======================================")
    print(f"TOTAL                  : {total}")
    print(f"READY                  : {len(ready)}")
    print(f"FAILED                 : {len(failed)}")
    print(f"INCOMPLETE/NOT DONE    : {len(incomplete)}")
    print("======================================")

    print("\nFiles generated:")
    print(f"  {ready_file}")
    print(f"  {failed_file}")
    print(f"  {incomplete_file}")
    print()


if __name__ == "__main__":
    main()
