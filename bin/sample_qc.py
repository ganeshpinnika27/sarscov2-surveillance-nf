#!/usr/bin/env python3
"""Per-sample QC for a SARS-CoV-2 consensus genome.

Combines depth of coverage, read mapping rate and the composition of the
consensus sequence into one pass or fail call with an explicit reason, which
is what a surveillance lab needs in order to release or withhold a sequence.
"""
import argparse
import re
import statistics
import sys
from pathlib import Path

IUPAC_AMBIGUOUS = set("RYSWKMBDHV")


def read_depth(path):
    """Return the per-base depth column of `samtools depth -aa`."""
    depths = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                depths.append(int(parts[2]))
    return depths


def read_flagstat(path):
    """Return (total reads, mapped reads) from a samtools flagstat report."""
    total = mapped = 0
    text = Path(path).read_text()
    for line in text.splitlines():
        if " in total " in line:
            total = int(line.split()[0])
        elif re.search(r"\bmapped\b", line) and "primary" not in line and "%" in line:
            mapped = int(line.split()[0])
            break
    return total, mapped


def read_consensus(path):
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


def longest_run(seq, char="N"):
    best = current = 0
    for base in seq:
        current = current + 1 if base == char else 0
        best = max(best, current)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--dataset", default="unknown")
    ap.add_argument("--primer-scheme", default="unknown")
    ap.add_argument("--primers-trimmed", default="true")
    ap.add_argument(
        "--library",
        default="amplicon",
        choices=["amplicon", "metagenomic"],
        help="metagenomic libraries are mostly host RNA, so the mapping-rate "
        "check does not apply to them",
    )
    ap.add_argument("--depth", required=True)
    ap.add_argument("--flagstat", required=True)
    ap.add_argument("--consensus", required=True)
    ap.add_argument("--min-depth", type=int, default=10)
    ap.add_argument("--min-completeness", type=float, default=79.0)
    ap.add_argument("--min-mean-depth", type=float, default=20.0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    depths = read_depth(args.depth)
    total_reads, mapped_reads = read_flagstat(args.flagstat)
    seq = read_consensus(args.consensus)

    genome_length = len(depths) or 1
    covered = sum(1 for d in depths if d >= args.min_depth)
    pct_covered = 100.0 * covered / genome_length
    mean_depth = statistics.fmean(depths) if depths else 0.0
    median_depth = statistics.median(depths) if depths else 0.0

    consensus_length = len(seq)
    n_count = seq.count("N")
    ambiguous = sum(1 for b in seq if b in IUPAC_AMBIGUOUS)
    # Completeness is the share of the consensus that is an unambiguous base.
    completeness = (
        100.0 * (consensus_length - n_count - ambiguous) / consensus_length
        if consensus_length
        else 0.0
    )
    pct_mapped = 100.0 * mapped_reads / total_reads if total_reads else 0.0

    # Reasons are collected rather than short-circuited, so a report can show
    # every way a sample failed.
    reasons = []
    if completeness < args.min_completeness:
        reasons.append(f"completeness {completeness:.1f}% < {args.min_completeness}%")
    if mean_depth < args.min_mean_depth:
        reasons.append(f"mean depth {mean_depth:.1f}x < {args.min_mean_depth}x")
    if total_reads == 0:
        reasons.append("no reads")
    elif args.library == "amplicon" and pct_mapped < 10.0:
        # On an amplicon run nearly every read should be viral, so a low rate
        # means the library is mostly something else: host, or contamination
        # in a negative control. A metagenomic run is mostly host by design,
        # so the same number says nothing and the check is skipped.
        reasons.append(f"only {pct_mapped:.1f}% of reads mapped")

    row = {
        "sample": args.sample,
        "dataset": args.dataset,
        "primer_scheme": args.primer_scheme,
        "primers_trimmed": str(args.primers_trimmed).lower(),
        "library": args.library,
        "total_reads": total_reads,
        "mapped_reads": mapped_reads,
        "pct_mapped": f"{pct_mapped:.2f}",
        "mean_depth": f"{mean_depth:.1f}",
        "median_depth": f"{median_depth:.0f}",
        "pct_genome_ge_mindepth": f"{pct_covered:.2f}",
        "consensus_length": consensus_length,
        "n_count": n_count,
        "ambiguous_count": ambiguous,
        "longest_n_run": longest_run(seq),
        "completeness_pct": f"{completeness:.2f}",
        "qc_status": "PASS" if not reasons else "FAIL",
        "qc_reason": "; ".join(reasons) if reasons else "",
    }

    with open(args.out, "w") as fh:
        fh.write("\t".join(row.keys()) + "\n")
        fh.write("\t".join(str(v) for v in row.values()) + "\n")

    print(f"{args.sample}: {row['qc_status']} completeness={completeness:.1f}%", file=sys.stderr)


if __name__ == "__main__":
    main()
