#!/usr/bin/env python
"""Populate the downloaded_timestamp column in CONSOLIDATED_SAMPLE_LIST.csv.

Reads brickyard_location for each sample, stats the file on disk to get its
mtime, and writes the timestamp. Updates paths from old brick layout to new
(inserts fasta/jungle/ after brick root) if needed.

Usage:
    source .env
    python src/populate_timestamps.py
"""

import csv
import os
from datetime import datetime

BRICK_ROOT = os.environ["BRICK_ROOT"]
FASTA_DIR = os.environ["FASTA_DIR"]

INPUT_CSV = "CONSOLIDATED_SAMPLE_LIST.csv"
OUTPUT_CSV = "CONSOLIDATED_SAMPLE_LIST.csv"

# Known path corrections for mangled or missing entries
PATH_OVERRIDES = {
    "hs37d5.fa": os.path.join(FASTA_DIR, "homo_sapiens/ddbj/hg19/fasta/hs37d5.fa.gz"),
    "hs37d5": os.path.join(FASTA_DIR, "homo_sapiens/misc/hl_blog/hg19/hs37d5.fa"),
}


def resolve_path(old_path: str, sample_name: str) -> str:
    """Resolve a brickyard path to an existing file on disk.

    Tries: override table, old path, new fasta/jungle/ layout, .gz variant.
    Returns the absolute path if found, or the original path if not.
    """
    if sample_name in PATH_OVERRIDES:
        override = PATH_OVERRIDES[sample_name]
        if os.path.exists(override):
            return override

    candidates = [old_path]

    old_prefix = BRICK_ROOT + "/"
    if old_path.startswith(old_prefix):
        relative = old_path[len(old_prefix):]
        new_path = os.path.join(FASTA_DIR, relative)
        candidates.append(new_path)
        if not new_path.endswith(".gz"):
            candidates.append(new_path + ".gz")

    if not old_path.endswith(".gz"):
        candidates.append(old_path + ".gz")

    for path in candidates:
        if os.path.exists(path):
            return path
    return old_path


def to_relative(abs_path: str) -> str:
    """Convert absolute brick path to relative (relative to BRICK_ROOT)."""
    prefix = BRICK_ROOT + "/"
    if abs_path.startswith(prefix):
        return abs_path[len(prefix):]
    return abs_path


def main():
    with open(INPUT_CSV) as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames
        rows = list(reader)

    found = 0
    missing = 0
    path_updates = 0

    for row in rows:
        sample_name = row["sample_name"].strip()
        old_path = row["brickyard_location"].strip()

        if not old_path and sample_name in PATH_OVERRIDES:
            old_path = PATH_OVERRIDES[sample_name]

        if not old_path:
            missing += 1
            continue

        path = resolve_path(old_path, sample_name)
        if path != old_path:
            path_updates += 1

        row["brickyard_location"] = to_relative(path)

        if os.path.exists(path):
            mtime = os.path.getmtime(path)
            row["downloaded_timestamp"] = datetime.fromtimestamp(mtime).strftime("%Y-%m-%d")
            found += 1
        else:
            row["downloaded_timestamp"] = ""
            missing += 1
            print(f"Missing: {path}")

    with open(OUTPUT_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Done: {found} timestamped, {missing} missing, {path_updates} paths updated")


if __name__ == "__main__":
    main()
