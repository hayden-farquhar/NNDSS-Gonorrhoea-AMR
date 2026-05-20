#!/usr/bin/env python3
"""
check_citation_order.py — verify Vancouver-style sequential citation ordering.

Reads a manuscript markdown file and verifies that:
  1. The in-text citation markers (e.g., ^1^, ^1-3^, ^2,5^) introduce references
     in the order 1, 2, 3, ..., N starting from 1.
  2. Every reference in the bibliography is cited in the body (no orphans).
  3. Every in-text citation has a matching bibliography entry.

Exit code 0 if all checks pass; exit code 1 if any check fails.

Usage:
  python3 scripts/check_citation_order.py <manuscript.md>

This script closes a gap that manuscript-evaluator Module 10 and integrity-check
did not cover — neither catches "first in-text citation is not ref 1" or
"citation order in body does not match bibliography order". See:
manuscript/sste/manuscript_evaluation_2026-05-20_v2.md for the SSTE pivot's
near-miss on this issue.
"""

import re
import sys
from pathlib import Path

def parse_citation_block(block):
    """Parse a citation marker content. Returns list of integer ref numbers.
    Handles ranges (e.g., '21-24', '21–24') and lists ('1,3,5')."""
    normalised = block.replace('–', '-').replace(' ', '')
    nums = []
    for p in normalised.split(','):
        if '-' in p:
            lo, hi = p.split('-')
            nums.extend(range(int(lo), int(hi) + 1))
        else:
            nums.append(int(p))
    return nums

def check(manuscript_path):
    text = Path(manuscript_path).read_text()
    ref_marker = "## References"
    ref_idx = text.find(ref_marker)
    if ref_idx == -1:
        print(f"[FAIL] No '## References' section found in {manuscript_path}")
        return 1

    body = text[:ref_idx]
    refs_section = text[ref_idx:]

    citation_pattern = re.compile(r'\^([0-9,–\- ]+)\^')

    # 1. Build order of first appearance
    order_seen = []
    seen = set()
    for m in citation_pattern.finditer(body):
        try:
            for n in parse_citation_block(m.group(1)):
                if n not in seen:
                    seen.add(n)
                    order_seen.append(n)
        except ValueError as e:
            print(f"[WARN] Could not parse citation marker '{m.group(0)}': {e}")

    # 2. Parse reference list numbers
    ref_nums = [int(n) for n in re.findall(r'^(\d+)\.\s', refs_section, re.MULTILINE)]

    # 3. Run checks
    errors = []

    # Check 3a: in-text citation order is sequential 1..N
    expected = list(range(1, len(order_seen) + 1))
    if order_seen != expected:
        # Find first deviation
        for i, (o, e) in enumerate(zip(order_seen, expected)):
            if o != e:
                errors.append(
                    f"In-text citation order violation: "
                    f"citation #{i+1} (in order of first appearance) is "
                    f"^{o}^ but should be ^{e}^. "
                    f"Vancouver style requires sequential numbering from 1."
                )
                break
        # Catch list-length mismatch
        if len(order_seen) != len(expected):
            errors.append(
                f"In-text unique citations: {len(order_seen)}, "
                f"but sequence breaks at first non-sequential reference."
            )

    # Check 3b: reference list is 1..N sequential
    expected_refs = list(range(1, len(ref_nums) + 1))
    if ref_nums != expected_refs:
        errors.append(
            f"Reference list numbering violation: list has numbers "
            f"{ref_nums[:5]}..., should be {expected_refs[:5]}..."
        )

    # Check 3c: orphans (in list but not cited)
    list_set = set(ref_nums)
    cited_set = set(order_seen)
    orphans = sorted(list_set - cited_set)
    if orphans:
        errors.append(
            f"Orphaned references (in list but never cited in body): {orphans}"
        )

    # Check 3d: missing (cited but not in list)
    missing = sorted(cited_set - list_set)
    if missing:
        errors.append(
            f"Missing references (cited in body but no list entry): {missing}"
        )

    # Report
    if not errors:
        print(f"[PASS] {manuscript_path}")
        print(f"  - {len(order_seen)} unique citations cited 1..{len(order_seen)} in order")
        print(f"  - {len(ref_nums)} references in bibliography, sequential")
        print(f"  - No orphans, no missing entries")
        return 0
    else:
        print(f"[FAIL] {manuscript_path}")
        for e in errors:
            print(f"  - {e}")
        return 1

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python3 scripts/check_citation_order.py <manuscript.md>")
        sys.exit(2)
    sys.exit(check(sys.argv[1]))
