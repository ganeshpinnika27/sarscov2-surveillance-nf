#!/usr/bin/env python3
"""Build a download manifest from the CDC benchmark sample sheets.

Reads the TSV sheets in data/raw/sheets, asks ENA for the FASTQ locations,
MD5 sums and library metadata of every run, and writes data/raw/manifest.tsv.

The sheets carry the benchmark truth: the expected Pangolin lineage, the
GenBank accession of the expected consensus genome, the outbreak introduction
label, or the reason a sample is expected to fail QC.
"""
import argparse
import csv
import io
import json
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_FIELDS = (
    "run_accession,fastq_ftp,fastq_md5,fastq_bytes,instrument_platform,"
    "instrument_model,library_layout,library_strategy,library_source,read_count"
)

# sheet name -> (dataset label, truth kind)
SHEETS = {
    "sars-cov-2-voivoc": ("voivoc", "lineage"),
    "sars-cov-2-nonvoivoc": ("nonvoivoc", "lineage"),
    "sars-cov-2-failedQC": ("failedqc", "qc_failure"),
    "sars-cov-2-SNF-A": ("boston", "outbreak"),
}

MISSING = {"", "-", "NA", "na", "None", "none"}


def read_sheet(path):
    """Return the data rows of a benchmark sheet.

    The files start with free-form key/value header lines, then a blank line,
    then the table. Find the table by its first column name instead of
    assuming a fixed number of header lines.
    """
    lines = path.read_text().splitlines()
    start = None
    for i, line in enumerate(lines):
        fields = line.split("\t")
        if "SRArun_acc" in fields:
            start = i
            break
    if start is None:
        raise ValueError(f"no table header found in {path}")
    body = "\n".join(lines[start:])
    return list(csv.DictReader(io.StringIO(body), delimiter="\t"))


def pick(row, *names):
    """First non-empty value among the given column names.

    The sheets are inconsistent about capitalisation, e.g. Lineage_v3.1.3 in
    some files and lineage_v3.1.3 in others.
    """
    lowered = {k.lower(): v for k, v in row.items() if k}
    for name in names:
        value = lowered.get(name.lower())
        if value is not None and value.strip() not in MISSING:
            return value.strip()
    return ""


def ena_lookup(run):
    params = {"accession": run, "result": "read_run", "fields": ENA_FIELDS, "format": "tsv"}
    url = f"{ENA}?{urllib.parse.urlencode(params)}"
    for _ in range(3):
        try:
            with urllib.request.urlopen(url, timeout=120) as fh:
                text = fh.read().decode()
            rows = text.strip().splitlines()
            if len(rows) < 2:
                return None
            return dict(zip(rows[0].split("\t"), rows[1].split("\t")))
        except Exception:
            continue
    return None


def choose_fastqs(meta):
    """Return [(url, md5, bytes), ...] for the reads of one run.

    ENA often lists a single-file submission alongside the split pair. Prefer
    the _1/_2 pair; fall back to the single file for single-end runs.
    """
    urls = [u for u in meta.get("fastq_ftp", "").split(";") if u]
    md5s = meta.get("fastq_md5", "").split(";")
    sizes = meta.get("fastq_bytes", "").split(";")
    files = list(zip(urls, md5s, sizes))
    pair = [f for f in files if f[0].endswith(("_1.fastq.gz", "_2.fastq.gz"))]
    if len(pair) == 2:
        return sorted(pair)
    single = [f for f in files if not f[0].endswith(("_1.fastq.gz", "_2.fastq.gz"))]
    return single[:1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheets", default="data/raw/sheets")
    ap.add_argument("--out", default="data/raw/manifest.tsv")
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    sheet_dir = Path(args.sheets)
    records = []
    for stem, (dataset, truth_kind) in SHEETS.items():
        path = sheet_dir / f"{stem}.tsv"
        if not path.exists():
            sys.exit(f"missing sheet: {path}")
        for row in read_sheet(path):
            run = pick(row, "SRArun_acc")
            if not run:
                continue  # reference rows (Wuhan-1) carry no run accession
            records.append(
                {
                    "dataset": dataset,
                    "truth_kind": truth_kind,
                    "run": run,
                    "strain": pick(row, "strain"),
                    "lineage_truth": pick(row, "Lineage_v3.1.3", "lineage_v3.1.3"),
                    "genbank_truth": pick(row, "nucleotide"),
                    "outbreak_truth": pick(row, "outbreak"),
                    "failure_truth": pick(row, "benchmark_dataset"),
                    "primer_scheme": pick(row, "primer_strategy") or "unknown",
                    "biosample": pick(row, "biosample_acc"),
                }
            )

    print(f"{len(records)} runs in {len(SHEETS)} sheets; querying ENA", file=sys.stderr)
    with ThreadPoolExecutor(args.threads) as pool:
        metas = list(pool.map(ena_lookup, [r["run"] for r in records]))

    out_rows, missing = [], []
    for rec, meta in zip(records, metas):
        if not meta or not meta.get("fastq_ftp"):
            missing.append(rec["run"])
            continue
        files = choose_fastqs(meta)
        if not files:
            missing.append(rec["run"])
            continue
        rec.update(
            {
                "platform": meta.get("instrument_platform", ""),
                "model": meta.get("instrument_model", ""),
                "layout": meta.get("library_layout", ""),
                "strategy": meta.get("library_strategy", ""),
                "source": meta.get("library_source", ""),
                "read_count": meta.get("read_count", ""),
                "fastq_1": "ftp://" + files[0][0],
                "md5_1": files[0][1],
                "fastq_2": "ftp://" + files[1][0] if len(files) > 1 else "",
                "md5_2": files[1][1] if len(files) > 1 else "",
                "bytes": sum(int(f[2]) for f in files if f[2]),
            }
        )
        out_rows.append(rec)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "dataset", "truth_kind", "run", "strain", "lineage_truth", "genbank_truth",
        "outbreak_truth", "failure_truth", "primer_scheme", "biosample", "platform",
        "model", "layout", "strategy", "source", "read_count", "fastq_1", "md5_1",
        "fastq_2", "md5_2", "bytes",
    ]
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out_rows)

    total = sum(r["bytes"] for r in out_rows)
    print(f"wrote {out} with {len(out_rows)} runs, {total / 1e9:.2f} GB", file=sys.stderr)
    if missing:
        print(f"not found in ENA ({len(missing)}): {' '.join(missing)}", file=sys.stderr)
        Path(out.parent / "missing_runs.txt").write_text("\n".join(missing) + "\n")


if __name__ == "__main__":
    main()
