#!/usr/bin/env bash
# Download everything the pipeline and the benchmark need.
#
#   bash scripts/00_download.sh             # reference, primers, sheets, truth, reads
#   bash scripts/00_download.sh --no-reads  # everything except the FASTQ files
#   bash scripts/00_download.sh --refs-only # reference and primers only (used by CI)
#
# Reads come from the ENA mirror of the SRA runs listed in the CDC benchmark
# sheets and are checked against the MD5 sums ENA publishes. Roughly 9 GB.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW="$ROOT/data/raw"
JOBS="${JOBS:-4}"
MODE="${1:-full}"
case "$MODE" in
  full)       WITH_READS=1; WITH_SHEETS=1 ;;
  --no-reads) WITH_READS=0; WITH_SHEETS=1 ;;
  --refs-only) WITH_READS=0; WITH_SHEETS=0 ;;
  *) echo "usage: $0 [--no-reads|--refs-only]" >&2; exit 1 ;;
esac

# Pinned source revisions so the download is reproducible.
CDC_COMMIT=7825be4af7f66cd4d0eb25c8b268ae3f44d66e1f
ARTIC_COMMIT=e6ddb7c4a21a65e1e4ae3c21129f9d08c2cac12f
CDC_RAW="https://raw.githubusercontent.com/CDCgov/datasets-sars-cov-2/$CDC_COMMIT/datasets"
ARTIC_BASE="https://raw.githubusercontent.com/artic-network/primer-schemes/$ARTIC_COMMIT/nCoV-2019"
NCBI_GENOME="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/858/895/GCF_009858895.2_ASM985889v3"
EFETCH="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

fetch() { # url dest
  [[ -s "$2" ]] && { echo "  have $(basename "$2")"; return; }
  mkdir -p "$(dirname "$2")"
  curl -fsSL --retry 5 --retry-delay 3 -o "$2.part" "$1"
  mv "$2.part" "$2"
  echo "  got $(basename "$2")"
}

md5_of() { # file -> md5 hex
  if command -v md5sum >/dev/null; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi
}

if [[ "$WITH_SHEETS" -eq 1 ]]; then
  echo "[1/6] CDC benchmark sheets"
  for s in sars-cov-2-SNF-A sars-cov-2-voivoc sars-cov-2-nonvoivoc sars-cov-2-failedQC \
           sars-cov-2-coronahit-rapid sars-cov-2-coronahit-routine; do
    fetch "$CDC_RAW/$s.tsv" "$RAW/sheets/$s.tsv"
  done
fi

echo "[2/6] Wuhan-1 reference (NC_045512.2) and annotation"
fetch "$NCBI_GENOME/GCF_009858895.2_ASM985889v3_genomic.fna.gz" "$RAW/reference/NC_045512.2.fa.gz"
fetch "$NCBI_GENOME/GCF_009858895.2_ASM985889v3_genomic.gff.gz" "$RAW/reference/NC_045512.2.gff.gz"
if [[ ! -s "$RAW/reference/NC_045512.2.fa" ]]; then
  # Use the bare accession as the sequence name so every downstream file agrees.
  gzip -dc "$RAW/reference/NC_045512.2.fa.gz" \
    | awk 'NR==1{print ">NC_045512.2"; next} {print}' > "$RAW/reference/NC_045512.2.fa"
  gzip -dc "$RAW/reference/NC_045512.2.gff.gz" > "$RAW/reference/NC_045512.2.gff"
  echo "  wrote NC_045512.2.fa and .gff"
fi

echo "[3/6] ARTIC primer schemes"
# The ARTIC BED files name the genome MN908947.3. That is the same sequence as
# NC_045512.2, but iVar matches on the name, so rewrite it to match the
# reference FASTA.
for v in V1 V3; do
  fetch "$ARTIC_BASE/$v/nCoV-2019.primer.bed" "$RAW/primers/.ARTIC_$v.raw.bed"
  if [[ ! -s "$RAW/primers/ARTIC_$v.primer.bed" ]]; then
    awk 'BEGIN{OFS="\t"} {$1="NC_045512.2"; print}' "$RAW/primers/.ARTIC_$v.raw.bed" \
      > "$RAW/primers/ARTIC_$v.primer.bed"
    echo "  wrote ARTIC_$v.primer.bed"
  fi
done

if [[ "$WITH_SHEETS" -eq 0 ]]; then
  echo "reference and primers only (--refs-only)"
  exit 0
fi

echo "[4/6] download manifest (queries ENA for run metadata)"
python3 "$ROOT/bin/build_manifest.py" --sheets "$RAW/sheets" --out "$RAW/manifest.tsv"

echo "[5/6] expected consensus genomes from GenBank"
if [[ ! -s "$RAW/truth/genbank_consensus.fa" ]]; then
  ACCS=$(awk -F'\t' 'NR>1 && $6 != "" {print $6}' "$RAW/manifest.tsv" | sort -u | paste -sd, -)
  if [[ -n "$ACCS" ]]; then
    mkdir -p "$RAW/truth"
    curl -fsSL --retry 5 --retry-delay 3 \
      --data-urlencode "db=nuccore" \
      --data-urlencode "id=$ACCS" \
      --data-urlencode "rettype=fasta" \
      --data-urlencode "retmode=text" \
      "$EFETCH" > "$RAW/truth/genbank_consensus.fa.part"
    mv "$RAW/truth/genbank_consensus.fa.part" "$RAW/truth/genbank_consensus.fa"
    echo "  got $(grep -c '^>' "$RAW/truth/genbank_consensus.fa") genomes"
  fi
else
  echo "  have genbank_consensus.fa"
fi

if [[ "$WITH_READS" -eq 0 ]]; then
  echo "skipping reads (--no-reads)"
  exit 0
fi

echo "[6/6] sequencing reads from ENA (about 9 GB, $JOBS at a time)"
TOTAL=$(awk -F'\t' 'NR>1 {n++} END {print n+0}' "$RAW/manifest.tsv")
echo "  $TOTAL runs"

# dataset, run, url, md5 for each FASTQ file, one per line
awk -F'\t' 'NR>1 {
    if ($17 != "") print $1 "\t" $3 "\t" $17 "\t" $18;
    if ($19 != "") print $1 "\t" $3 "\t" $19 "\t" $20;
  }' "$RAW/manifest.tsv" > "$RAW/.fastq_jobs.tsv"

export RAW
# Always returns 0. A transfer that fails must not abort the other 280 files,
# so failures are reported and retried by the pass loop below instead.
download_one() {
  IFS=$'\t' read -r dataset run url md5 <<< "$1"
  dest="$RAW/fastq/$dataset/$(basename "$url")"
  checksum() {
    if command -v md5sum >/dev/null; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi
  }
  if [[ -s "$dest" ]]; then
    [[ "$(checksum "$dest")" == "$md5" ]] && return 0
    echo "  md5 mismatch, refetching $(basename "$dest")"
    rm -f "$dest"
  fi
  mkdir -p "$(dirname "$dest")"
  # ENA serves the same paths over https, which behaves better than ftp here.
  if ! curl -fsSL --retry 5 --retry-delay 5 --speed-time 120 --speed-limit 1024 \
        -o "$dest.part" "${url/ftp:\/\//https://}"; then
    echo "  transfer failed: $run $(basename "$url")" >&2
    rm -f "$dest.part"
    return 0
  fi
  if [[ "$(checksum "$dest.part")" != "$md5" ]]; then
    echo "  md5 did not match after download: $run $(basename "$url")" >&2
    rm -f "$dest.part"
    return 0
  fi
  mv "$dest.part" "$dest"
}
export -f download_one

# Work through the list, then retry whatever is still missing. ENA drops
# connections under load, so a couple of extra passes is normal.
for pass in 1 2 3; do
  remaining=0
  : > "$RAW/.todo.tsv"
  while IFS=$'\t' read -r dataset run url md5; do
    dest="$RAW/fastq/$dataset/$(basename "$url")"
    if [[ ! -s "$dest" ]]; then
      printf '%s\t%s\t%s\t%s\n' "$dataset" "$run" "$url" "$md5" >> "$RAW/.todo.tsv"
      remaining=$((remaining + 1))
    fi
  done < "$RAW/.fastq_jobs.tsv"

  [[ "$remaining" -eq 0 ]] && break
  echo "  pass $pass: $remaining files to fetch"
  tr '\n' '\0' < "$RAW/.todo.tsv" \
    | xargs -0 -P "$JOBS" -I{} bash -c 'download_one "$@"' _ {} || true
done

# Report anything still missing rather than failing silently.
still_missing=0
while IFS=$'\t' read -r dataset run url md5; do
  [[ -s "$RAW/fastq/$dataset/$(basename "$url")" ]] || still_missing=$((still_missing + 1))
done < "$RAW/.fastq_jobs.tsv"

rm -f "$RAW/.fastq_jobs.tsv" "$RAW/.todo.tsv"
echo "done: $(find "$RAW/fastq" -name '*.fastq.gz' | wc -l | tr -d ' ') files, $(du -sh "$RAW/fastq" | cut -f1)"
if [[ "$still_missing" -gt 0 ]]; then
  echo "WARNING: $still_missing files could not be downloaded; rerun this script to retry" >&2
  exit 1
fi
