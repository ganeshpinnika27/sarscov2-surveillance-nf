#!/usr/bin/env python3
"""Check that the smoke test recovered what was planted in the synthetic data.

Verifies that every planted substitution is called at consensus level, that no
extra consensus-level variants appear, and that the QC step passes and fails
the samples it is supposed to. Exits non-zero if any check fails.
"""
import argparse
import csv
import sys
from pathlib import Path

CONSENSUS_FREQ = 0.75


def load_truth(path):
    with open(path) as fh:
        return {row["sample"]: row for row in csv.DictReader(fh, delimiter="\t")}


def load_called_variants(path):
    """Consensus-level variants from an iVar variants table."""
    called = set()
    if not path.exists():
        return called
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            try:
                freq = float(row["ALT_FREQ"])
            except (KeyError, ValueError):
                continue
            if freq < CONSENSUS_FREQ:
                continue
            if row.get("PASS", "TRUE").upper() not in ("TRUE", "1"):
                continue
            alt = row["ALT"]
            if alt.startswith(("+", "-")):
                continue  # indels are not part of the planted truth
            called.add(f"{row['POS']}{alt}")
    return called


def load_qc(path):
    with open(path) as fh:
        return {row["sample"]: row for row in csv.DictReader(fh, delimiter="\t")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", default="tests/data/truth.tsv")
    ap.add_argument("--results", default="results_test")
    args = ap.parse_args()

    truth = load_truth(args.truth)
    results = Path(args.results)
    qc_path = results / "qc_summary.tsv"
    if not qc_path.exists():
        sys.exit(f"missing {qc_path}; did the pipeline run?")
    qc = load_qc(qc_path)

    failures = []
    for sample, expected in sorted(truth.items()):
        if sample not in qc:
            failures.append(f"{sample}: missing from qc_summary.tsv")
            continue

        observed_qc = qc[sample]["qc_status"]
        if observed_qc != expected["expected_qc"]:
            failures.append(
                f"{sample}: QC {observed_qc}, expected {expected['expected_qc']} "
                f"({qc[sample]['qc_reason'] or 'no reason given'})"
            )

        # A sample that is meant to fail has too little depth to call variants,
        # so only its QC verdict is checked.
        if expected["expected_qc"] == "FAIL":
            print(f"{sample}: QC {observed_qc} as expected")
            continue

        wanted = set(filter(None, expected["expected_substitutions"].split(";")))
        called = load_called_variants(results / "variants" / f"{sample}.variants.tsv")
        missing = wanted - called
        extra = called - wanted
        if missing:
            failures.append(f"{sample}: planted variants not called: {sorted(missing)}")
        if extra:
            failures.append(f"{sample}: unexpected consensus variants: {sorted(extra)}")
        if not missing and not extra:
            print(f"{sample}: QC {observed_qc}, {len(wanted)} planted variants recovered")

    if failures:
        print("\nFAILED:", file=sys.stderr)
        for line in failures:
            print(f"  {line}", file=sys.stderr)
        sys.exit(1)
    print(f"\nall checks passed for {len(truth)} synthetic samples")


if __name__ == "__main__":
    main()
