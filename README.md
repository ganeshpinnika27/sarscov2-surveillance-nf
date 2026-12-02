# SARS-CoV-2 Genomic Surveillance Pipeline

A Nextflow pipeline that turns raw sequencing reads into consensus genomes,
lineage assignments, QC verdicts and an outbreak phylogeny, benchmarked
end to end against the CDC's published truth datasets.

The pipeline is the engineering. The benchmark is the point: every component
is scored against a dataset built specifically to test it, so the README
reports how well it works rather than only what it does.

| | |
|---|---|
| **Input** | 141 public Illumina runs, 8.9 GB |
| **Output** | Consensus genomes, variants, lineage calls, per-sample QC, SNP distances, a tree, a MultiQC report |
| **Runtime** | About 25 minutes for all 141 samples on a laptop (10 cores) |
| **Benchmarked on** | Lineage calls, consensus accuracy, QC decisions, outbreak structure |

## The pipeline

```
reads -> fastp -> minimap2 -> iVar primer trim -> variants + consensus + QC
      -> Pangolin / Nextclade -> MAFFT -> SNP distances -> IQ-TREE -> MultiQC
```

Each sample carries its own primer scheme and library type, so amplicon and
metagenomic runs are processed correctly in one batch, which is what a real
surveillance laboratory receives. A sample whose scheme has no published BED
file still produces a consensus and is flagged in the QC table as untrimmed
rather than silently dropped.

```bash
conda env create -f environment.yml && conda activate pathogen
bash scripts/00_download.sh      # 8.9 GB of reads plus references
./run_all.sh --test              # synthetic smoke test, under a minute
./run_all.sh                     # all 141 samples, then the benchmark
```

Profiles: `local` (tools on PATH), `conda`, `docker`, `slurm`, `test`.

## Data

The [CDC benchmark datasets](https://github.com/CDCgov/datasets-sars-cov-2)
exist to test surveillance bioinformatics, and each one targets a different
part of a pipeline.

| Dataset | Samples | What it tests | Truth |
|---|---|---|---|
| VOI/VOC lineages | 16 | Lineage assignment for variants of concern | Expert Pango lineage |
| Non-VOI/VOC lineages | 38 | Lineage assignment generally, and consensus accuracy | Pango lineage plus GenBank genome |
| Boston outbreak (SNF-A) | 63 | Whether transmission structure is recovered | Three known introductions, plus GenBank genomes |
| Failed QC | 24 | Whether bad samples are caught | The documented failure reason for each |

Reads come from the ENA mirror of the listed SRA runs and are verified against
published MD5 sums. Reference: Wuhan-1 (NC_045512.2). Primer schemes: ARTIC V1
and V3, pinned to a specific commit.

Citation: Xiaoli L, Hagey JV, et al. Benchmark datasets for SARS-CoV-2
surveillance bioinformatics. *PeerJ* 10:e13821 (2022).

## Results

All numbers below come from one run of `./run_all.sh` over 141 samples.
Tables and figures are in `results/benchmark/`.

### Consensus genomes are essentially exact

101 samples have a submitted GenBank genome to compare against. Called and
expected sequences were aligned to the reference and compared base by base.

| Measure | Value |
|---|---|
| Genomes compared | 101 |
| **Identical to GenBank** | **100 of 101 (99.0%)** |
| Sites compared | 2,993,115 |
| Total mismatching bases | **1** |
| Overall identity | **99.99997%** |

One disagreeing base across three million. For a consensus-calling pipeline
this is the result that matters most, and it is as good as the comparison can
show.

### Lineage assignment: 87% correct, and the failures are under-calls

| Outcome | Samples | Meaning |
|---|---|---|
| Exact match | 47 | Same lineage as the 2021 expert label |
| Ancestor | 6 | A parent lineage, so correct but less precise |
| Mismatch | 1 | A different branch |
| **Correct (exact)** | **47 of 54 (87.0%)** | |

- **No variant of concern was misassigned.** Of the 16 VOI/VOC samples, 14 were
  exact and 2 were under-called as B.1 rather than B.1.525. Both of those were
  flagged by QC, at 71% and 77% genome completeness. For surveillance that is
  the failure mode you want: under-call and flag, rather than confidently name
  the wrong variant.
- The remaining 5 errors are all under-calls in samples that **passed** QC at
  94 to 99.6% completeness, so genome completeness does not predict whether a
  lineage call will be precise.
- The truth labels were written with Pangolin 3.1.3 in 2021 and the calls here
  use Pangolin 4.4 with pangolin-data 1.41. Lineage naming is aliased, so
  `pango.py` compares calls by expanding aliases to full paths and treating a
  descendant as correct. **This changed nothing** for this panel: alias-aware
  and plain string matching both give 47 of 54, because these particular names
  are still current. The check was necessary to know that, and is reported
  rather than quietly dropped.

### The outbreak separates cleanly

SNP distances between the 63 Boston consensus genomes, restricted to samples
that passed QC, grouped by the three documented introductions.

| | Pairs | Median SNPs | Mean SNPs |
|---|---|---|---|
| Same introduction | 1,602 | **0** | 0.55 |
| Different introductions | 351 | **7** | 6.53 |

Mann-Whitney p = 5e-222. Genomes from one introduction are typically identical,
and genomes from different introductions differ by about seven bases. The
transmission structure is recovered from sequence alone.

### QC catches half the bad samples, and that is the honest answer

The failed-QC dataset contains 24 samples spanning eight documented failure
modes. Depth and completeness thresholds were scored against them, with the
two lineage panels as the samples that should pass.

| Measure | Value |
|---|---|
| Bad samples caught | **12 of 24 (50.0% sensitivity)** |
| Good samples passed | **48 of 54 (88.9% specificity)** |

This is the weakest component and the most informative one. Thresholds on
genome completeness, mean depth and mapping rate catch samples that failed by
being empty or shallow. They do not catch the failure modes that produce a
complete-looking genome: a frameshift that would fail VADR, or a contaminated
negative control that assembles fine. Catching those needs structural checks
such as Nextclade's frameshift and stop-codon QC, which the pipeline runs and
reports but does not currently gate on.

The 6 good samples wrongly failed were all below the 79% completeness
threshold, which is a defensible place to draw the line for release but is a
choice, not a fact.

![Benchmark](results/benchmark/figures/fig4_outbreak_snps.png)

## Engineering notes worth knowing

These were real problems found while building this, and each is a trap that
would bite anyone writing a similar pipeline.

- **Uncapped pileup depth is the single biggest cost.** `samtools mpileup -d 0`
  is the iVar documentation default, but deep amplicon samples reach thousands
  of reads per position and mpileup emits a read-base string that long for
  every position, which iVar parses character by character. Tasks took 1 to 15
  minutes each. Capping at 2,000, still far above any depth a call depends on,
  reduced that to seconds.
- **Restrict the pileup to the reference region.** Metagenomic libraries are
  mostly host RNA, so their BAMs carry millions of unmapped reads. Without
  `-r`, every one of them is streamed.
- **`--add`, not `--addfragments`, for full-length genomes.** MAFFT's
  `--addfragments` runs a placement search designed for short reads. On 63
  complete genomes it had not finished after 20 minutes; `--add` takes about a
  minute.
- **Resource requests are not free.** The first version requested 4 cpus and
  6 GB per task, copied from human-genome defaults. For a 30 kb virus that
  does not make a task faster, it just stops other samples running alongside
  it. Right-sizing to 1 to 2 cpus was a severalfold speedup.
- **Low mapping rate is not a failure for every library.** Flagging samples
  where under 10% of reads map is right for amplicon data and wrong for
  metagenomic data, which is mostly host by design. Samples carry a library
  type and the check applies only to amplicon runs.
- **`set -euo pipefail` plus a failing download aborts everything.** One MD5
  mismatch killed the download script and left half the files unfetched. It
  now retries in passes and reports what is still missing.
- **`-resume` with no argument resumes the most recent run**, which after a
  test run is the test run, silently discarding the cache. Pass the session ID.

## Limitations

- Only Illumina data. The CoronaHiT Nanopore datasets are downloaded but not
  analysed; nanopore needs a different variant-calling approach.
- 19 of the 24 failed-QC samples use a CDC in-house primer scheme with no
  published BED file, so their primers are not trimmed. They are judged on QC,
  not on consensus accuracy, and the QC table records them as untrimmed.
- The depth cap means allele fractions at extremely deep sites are estimated
  from a 2,000-read subsample. Unbiased, slightly noisier, immaterial at the
  3% reporting threshold.
- PatchCamelyon-style slide or batch effects have no analogue here, but the
  benchmark samples were selected by the CDC and are not a random sample of
  surveillance data.
- QC thresholds were set from published surveillance practice, not tuned on
  this benchmark. Tuning them against the failed-QC set would raise
  sensitivity and would no longer be an honest evaluation.

## Repository

```
main.nf              workflow
modules/             one file per stage: reads, consensus, lineage, phylo, report
conf/test.config     smoke-test profile
bin/                 sample_qc.py, snp_distance.py, benchmark.py, pango.py, helpers
scripts/00_download.sh
tests/               synthetic data with planted variants, and the checker
```

The smoke test builds synthetic reads from the real reference with known
mutations planted at known positions, runs the whole pipeline, and asserts the
pipeline recovered exactly those mutations and failed the deliberately shallow
sample. It runs in GitHub Actions on every push.
