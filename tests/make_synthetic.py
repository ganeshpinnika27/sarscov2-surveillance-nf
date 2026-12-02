#!/usr/bin/env python3
"""Build a tiny synthetic dataset for the pipeline smoke test.

Simulates amplicon reads from the real Wuhan-1 reference with known mutations
planted in known samples, so the test can check that the pipeline recovers
them rather than only that it runs. One sample is deliberately given very few
reads so the QC step has something to fail.

Nothing here is used for any reported result.
"""
import argparse
import csv
import gzip
import random
from pathlib import Path

# sample -> (planted substitutions as {1-based position: base}, read depth)
PLAN = {
    "SYN_clean":     ({3037: "T", 14408: "T", 23403: "G"}, 60),
    "SYN_mutant":    ({3037: "T", 14408: "T", 23403: "G", 21618: "G"}, 60),
    "SYN_reference": ({}, 60),
    "SYN_lowdepth":  ({3037: "T"}, 2),   # expected to fail the QC threshold
}

READ_LENGTH = 150
FRAGMENT = 350


def read_reference(path):
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


def mutate(reference, substitutions):
    bases = list(reference)
    for pos, base in substitutions.items():
        bases[pos - 1] = base
    return "".join(bases)


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def write_pair(genome, out_1, out_2, depth, rng, error_rate=0.001):
    """Write paired reads tiled across the genome at roughly `depth` coverage."""
    step = max(1, (FRAGMENT * 2) // max(depth, 1))
    records_1, records_2 = [], []
    index = 0
    for start in range(0, len(genome) - FRAGMENT, step):
        fragment = genome[start:start + FRAGMENT]
        read_1 = fragment[:READ_LENGTH]
        read_2 = revcomp(fragment[-READ_LENGTH:])
        read_1 = add_errors(read_1, rng, error_rate)
        read_2 = add_errors(read_2, rng, error_rate)
        name = f"synthetic_read_{index}"
        records_1.append(f"@{name}/1\n{read_1}\n+\n{'I' * len(read_1)}\n")
        records_2.append(f"@{name}/2\n{read_2}\n+\n{'I' * len(read_2)}\n")
        index += 1

    with gzip.open(out_1, "wt") as fh:
        fh.write("".join(records_1))
    with gzip.open(out_2, "wt") as fh:
        fh.write("".join(records_2))
    return index


def add_errors(read, rng, rate):
    if rate <= 0:
        return read
    bases = list(read)
    for i, base in enumerate(bases):
        if base in "ACGT" and rng.random() < rate:
            bases[i] = rng.choice([b for b in "ACGT" if b != base])
    return "".join(bases)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reference", default="data/raw/reference/NC_045512.2.fa")
    ap.add_argument("--outdir", default="tests/data")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    reference = read_reference(args.reference)
    if len(reference) < 29000:
        raise SystemExit(
            f"reference looks wrong ({len(reference)} bp); run scripts/00_download.sh first"
        )

    outdir = Path(args.outdir)
    fastq_dir = outdir / "fastq" / "synthetic"
    fastq_dir.mkdir(parents=True, exist_ok=True)

    rows, truth = [], []
    for sample, (substitutions, depth) in PLAN.items():
        genome = mutate(reference, substitutions)
        read_1 = fastq_dir / f"{sample}_1.fastq.gz"
        read_2 = fastq_dir / f"{sample}_2.fastq.gz"
        pairs = write_pair(genome, read_1, read_2, depth, rng)
        rows.append(
            {
                "sample": sample,
                "dataset": "synthetic",
                # No real primers were used, so nothing should be trimmed.
                "primer_scheme": "none",
                "library": "amplicon",
                "fastq_1": str(read_1.resolve()),
                "fastq_2": str(read_2.resolve()),
            }
        )
        truth.append(
            {
                "sample": sample,
                "expected_substitutions": ";".join(
                    f"{pos}{base}" for pos, base in sorted(substitutions.items())
                ),
                "expected_qc": "FAIL" if depth < 10 else "PASS",
                "read_pairs": pairs,
            }
        )
        print(f"{sample}: {pairs} read pairs, {len(substitutions)} planted substitutions")

    sheet = outdir / "samplesheet.csv"
    with sheet.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=["sample", "dataset", "primer_scheme", "library", "fastq_1", "fastq_2"]
        )
        writer.writeheader()
        writer.writerows(rows)

    truth_path = outdir / "truth.tsv"
    with truth_path.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sample", "expected_substitutions", "expected_qc", "read_pairs"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(truth)

    print(f"wrote {sheet} and {truth_path}")


if __name__ == "__main__":
    main()
