#!/usr/bin/env python3
"""Check that a BWAOPT_SEED_MEMO_VERIFY=1 run verified every expected read."""

import argparse
from pathlib import Path
import re

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("log", type=Path, help="aligner stderr from the verification run")
parser.add_argument("reads", type=int, help="expected number of input reads")
parser.add_argument("--require-hits", action="store_true", help="require at least one replayed read")
args = parser.parse_args()

receipts = re.findall(
    r"^\[SEED-MEMO\] reads=(\d+) candidates=(\d+) hits=(\d+) entries=(\d+) "
    r"bytes=(\d+) cap=(\d+) verified=(\d+)$",
    args.log.read_text(),
    re.MULTILINE,
)
if len(receipts) != 1:
    parser.exit(1, "Expected one seed memo verification receipt\n")
reads, candidates, hits, entries, used, cap, checked = map(int, receipts[0])
if checked != reads or reads != args.reads:
    parser.exit(1, f"Expected {args.reads} verified reads, got {checked} of {reads}\n")
if not 0 <= hits <= candidates <= reads or not 0 < used <= cap <= 2**30:
    parser.exit(1, "Invalid hit counts or memory use\n")
if args.require_hits and (hits == 0 or entries == 0):
    parser.exit(1, "Expected at least one replayed read\n")
print(f"PASS {checked} exact SMEM, SAL and filtered chain comparisons, including {hits} hits")
