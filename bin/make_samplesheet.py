#!/usr/bin/env python3
"""Turn the download manifest into a pipeline samplesheet.

Maps each sample's reported primer strategy onto a primer scheme name. The
pipeline looks for <scheme>.primer.bed and leaves primers in place when no BED
exists, so an unknown or metagenomic sample still produces a consensus and is
flagged in the QC table rather than being dropped.
"""
import argparse
import csv
from pathlib import Path

# Reported strategy -> scheme name used for the BED file. "none" means there
# are no primers to trim (metagenomic libraries) or the scheme is not known.
SCHEME_MAP = {
    "ARTIC_V3": "ARTIC_V3",
    "ARTIC_V1": "ARTIC_V1",
    "CDC in house multiplex PCR primers": "CDC_multiplex",
    "RandomPrimer-SSIV_NexteraXT": "none",
    "unknown": "none",
    "none": "none",
    "": "none",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default="data/raw/manifest.tsv")
    ap.add_argument("--fastq-dir", default="data/raw/fastq")
    ap.add_argument("--out", default="samplesheet.csv")
    ap.add_argument("--datasets", nargs="*", help="limit to these datasets")
    ap.add_argument(
        "--require-files",
        action="store_true",
        help="skip rows whose FASTQ files are not on disk",
    )
    args = ap.parse_args()

    fastq_dir = Path(args.fastq_dir)
    rows, skipped = [], []
    with open(args.manifest) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if args.datasets and rec["dataset"] not in args.datasets:
                continue
            scheme = SCHEME_MAP.get(rec["primer_scheme"], "none")
            paths = []
            for key in ("fastq_1", "fastq_2"):
                url = rec[key]
                paths.append(
                    str((fastq_dir / rec["dataset"] / Path(url).name).resolve())
                    if url
                    else ""
                )
            if args.require_files and not Path(paths[0]).exists():
                skipped.append(rec["run"])
                continue
            # Amplicon and metagenomic libraries are judged differently: a
            # metagenomic run is mostly host RNA, so a low fraction of reads
            # mapping to SARS-CoV-2 is normal rather than a failure.
            library = (
                "amplicon"
                if scheme != "none" or rec.get("strategy") == "AMPLICON"
                else "metagenomic"
            )
            rows.append(
                {
                    "sample": rec["run"],
                    "dataset": rec["dataset"],
                    "primer_scheme": scheme,
                    "library": library,
                    "fastq_1": paths[0],
                    "fastq_2": paths[1],
                }
            )

    out = Path(args.out)
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=["sample", "dataset", "primer_scheme", "library", "fastq_1", "fastq_2"]
        )
        writer.writeheader()
        writer.writerows(rows)

    counts = {}
    for row in rows:
        counts[row["dataset"]] = counts.get(row["dataset"], 0) + 1
    print(f"wrote {out} with {len(rows)} samples: " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))
    if skipped:
        print(f"skipped {len(skipped)} samples with no FASTQ on disk")


if __name__ == "__main__":
    main()
