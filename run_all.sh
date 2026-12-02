#!/usr/bin/env bash
# Run the pipeline and the benchmark end to end.
#
#   ./run_all.sh --test     synthetic smoke test, about a minute
#   ./run_all.sh            all 141 benchmark samples, then the benchmark
#
# Expects the `pathogen` conda environment and scripts/00_download.sh to have
# been run first.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

MODE="${1:-full}"

# Activate the environment so nextflow, java and every tool come from it.
# CONDA_PREFIX_OVERRIDE lets a cluster point at an environment elsewhere.
ENV_PREFIX="${CONDA_PREFIX_OVERRIDE:-$(conda info --base 2>/dev/null)/envs/pathogen}"
if [[ -d "$ENV_PREFIX" ]]; then
    export PATH="$ENV_PREFIX/bin:$PATH"
    export JAVA_HOME="$ENV_PREFIX/lib/jvm"
elif ! command -v nextflow >/dev/null; then
    echo "cannot find the pathogen environment; run: mamba env create -f environment.yml" >&2
    exit 1
fi

if [[ "$MODE" == "--test" ]]; then
    echo "=== building synthetic test data"
    python tests/make_synthetic.py \
        --reference data/raw/reference/NC_045512.2.fa \
        --outdir tests/data

    echo "=== running pipeline on synthetic data"
    nextflow run main.nf -profile local,test -resume

    echo "=== checking results against the planted truth"
    python tests/check_test_run.py \
        --truth tests/data/truth.tsv --results results_test
    echo "test passed"
    exit 0
fi

echo "=== building samplesheet"
python bin/make_samplesheet.py \
    --manifest data/raw/manifest.tsv \
    --fastq-dir data/raw/fastq \
    --out samplesheet.csv \
    --require-files

echo "=== running pipeline"
nextflow run main.nf -profile local \
    --input samplesheet.csv --outdir results -resume

echo "=== benchmarking against the CDC truth sets"
python bin/benchmark.py \
    --manifest data/raw/manifest.tsv \
    --results results \
    --truth-fasta data/raw/truth/genbank_consensus.fa \
    --outdir results/benchmark

echo "=== done"
echo "pipeline output : results/"
echo "benchmark output: results/benchmark/"
