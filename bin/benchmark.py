#!/usr/bin/env python3
"""Score the pipeline against the CDC SARS-CoV-2 benchmark truth sets.

Four questions, one per dataset:

  lineage   are Pango calls correct, allowing for naming that has moved on
            since the labels were written (voivoc, nonvoivoc)
  consensus does the consensus genome match the submitted GenBank sequence
            base for base (nonvoivoc, boston)
  qc        does QC fail the samples that are meant to fail and pass the rest
            (failedqc against the two lineage panels)
  outbreak  do SNP distances separate the three known introductions (boston)
"""
import argparse
import csv
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pango

VALID = set("ACGT")
LINEAGE_DATASETS = ("voivoc", "nonvoivoc")


# --------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------
def read_tsv(path, delimiter="\t"):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def read_fasta(path):
    records, name, seq = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(seq).upper()
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
    if name is not None:
        records[name] = "".join(seq).upper()
    return records


def write_fasta(records, path):
    with open(path, "w") as fh:
        for name, seq in records.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


# --------------------------------------------------------------------------
# 1. lineage accuracy
# --------------------------------------------------------------------------
def benchmark_lineage(manifest, pangolin_rows, nextclade_rows, outdir):
    aliases = pango.load_aliases()
    if not aliases:
        print("warning: pangolin alias key not found; alias-aware scoring disabled", file=sys.stderr)

    called = {r["taxon"]: r for r in pangolin_rows}
    nextclade = {r["seqName"]: r for r in nextclade_rows}

    rows = []
    for rec in manifest:
        if rec["dataset"] not in LINEAGE_DATASETS or not rec["lineage_truth"]:
            continue
        sample = rec["run"]
        call = called.get(sample, {})
        lineage = call.get("lineage", "Unassigned")
        relation = pango.relationship(lineage, rec["lineage_truth"], aliases)
        nc = nextclade.get(sample, {})
        rows.append(
            {
                "sample": sample,
                "dataset": rec["dataset"],
                "truth_lineage_2021": rec["lineage_truth"],
                "called_lineage": lineage,
                "called_expanded": pango.expand(lineage, aliases),
                "truth_expanded": pango.expand(rec["lineage_truth"], aliases),
                "relationship": relation,
                "correct": "yes" if pango.is_correct(relation) else "no",
                "exact_string_match": "yes" if lineage == rec["lineage_truth"] else "no",
                "scorpio_call": call.get("scorpio_call", ""),
                "pangolin_qc": call.get("qc_status", ""),
                "nextclade_clade": nc.get("clade", ""),
                "nextclade_pango": nc.get("Nextclade_pango", ""),
                "nextclade_qc": nc.get("qc.overallStatus", ""),
            }
        )

    out = outdir / "lineage_accuracy.tsv"
    write_rows(rows, out)

    total = len(rows)
    exact_string = sum(1 for r in rows if r["exact_string_match"] == "yes")
    correct = sum(1 for r in rows if r["correct"] == "yes")
    relations = defaultdict(int)
    for r in rows:
        relations[r["relationship"]] += 1

    summary = {
        "samples": total,
        "exact_string_match": exact_string,
        "exact_string_match_pct": pct(exact_string, total),
        "correct_alias_aware": correct,
        "correct_alias_aware_pct": pct(correct, total),
        **{f"relationship_{k}": v for k, v in sorted(relations.items())},
    }
    print(f"\nlineage: {correct}/{total} correct ({summary['correct_alias_aware_pct']}%), "
          f"{exact_string}/{total} identical strings ({summary['exact_string_match_pct']}%)")
    for k, v in sorted(relations.items()):
        print(f"  {k}: {v}")
    return rows, summary


# --------------------------------------------------------------------------
# 2. consensus accuracy
# --------------------------------------------------------------------------
def benchmark_consensus(manifest, consensus, truth_fasta, reference, outdir, threads=4):
    """Compare each consensus genome to its submitted GenBank sequence.

    Both are put into reference coordinates with one mafft run, so positions
    are directly comparable and indels do not shift the comparison.
    """
    truth = read_fasta(truth_fasta)
    # GenBank FASTA headers carry the versioned accession, e.g. MT520263.1.
    by_accession = {}
    for name, seq in truth.items():
        by_accession[name] = seq
        by_accession[name.split(".")[0]] = seq

    pairs = []
    for rec in manifest:
        accession = rec["genbank_truth"]
        sample = rec["run"]
        if not accession or sample not in consensus:
            continue
        seq = by_accession.get(accession) or by_accession.get(accession.split(".")[0])
        if seq:
            pairs.append((sample, rec["dataset"], accession, seq))

    if not pairs:
        print("consensus: no samples with a GenBank truth sequence", file=sys.stderr)
        return [], {}

    print(f"\nconsensus: aligning {len(pairs)} called and expected genomes to the reference")
    records = {}
    for sample, _, _, seq in pairs:
        records[f"{sample}__called"] = consensus[sample]
        records[f"{sample}__truth"] = seq

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        write_fasta(records, tmp / "input.fa")
        aligned_path = tmp / "aligned.fa"
        with open(aligned_path, "w") as fh:
            # --add, not --addfragments: both the called and the expected
            # sequences are complete genomes, and --addfragments runs a much
            # more expensive placement search meant for short reads.
            subprocess.run(
                ["mafft", "--thread", str(threads), "--keeplength",
                 "--add", str(tmp / "input.fa"), str(reference)],
                stdout=fh, stderr=subprocess.DEVNULL, check=True,
            )
        aligned = read_fasta(aligned_path)

    rows = []
    for sample, dataset, accession, _ in pairs:
        a = aligned.get(f"{sample}__called")
        b = aligned.get(f"{sample}__truth")
        if a is None or b is None:
            continue
        compared = mismatches = 0
        for base_a, base_b in zip(a, b):
            if base_a in VALID and base_b in VALID:
                compared += 1
                if base_a != base_b:
                    mismatches += 1
        called_n = sum(1 for base in a if base not in VALID)
        truth_n = sum(1 for base in b if base not in VALID)
        rows.append(
            {
                "sample": sample,
                "dataset": dataset,
                "genbank_accession": accession,
                "sites_compared": compared,
                "mismatches": mismatches,
                "identity_pct": f"{100.0 * (compared - mismatches) / compared:.4f}" if compared else "",
                "called_ambiguous_sites": called_n,
                "truth_ambiguous_sites": truth_n,
            }
        )

    out = outdir / "consensus_accuracy.tsv"
    write_rows(rows, out)

    total_sites = sum(r["sites_compared"] for r in rows)
    total_mismatch = sum(r["mismatches"] for r in rows)
    perfect = sum(1 for r in rows if r["mismatches"] == 0)
    summary = {
        "genomes": len(rows),
        "total_sites_compared": total_sites,
        "total_mismatches": total_mismatch,
        "overall_identity_pct": f"{100.0 * (total_sites - total_mismatch) / total_sites:.5f}" if total_sites else "",
        "genomes_identical_to_genbank": perfect,
        "genomes_identical_pct": pct(perfect, len(rows)),
        "median_mismatches": median([r["mismatches"] for r in rows]),
    }
    print(f"consensus: {perfect}/{len(rows)} genomes identical to GenBank; "
          f"overall identity {summary['overall_identity_pct']}% over {total_sites:,} sites")
    return rows, summary


# --------------------------------------------------------------------------
# 3. QC detection
# --------------------------------------------------------------------------
def benchmark_qc(manifest, qc_rows, outdir):
    """Does QC fail the samples designed to fail and pass the good panels?"""
    qc = {r["sample"]: r for r in qc_rows}
    expected_by_sample = {}
    for rec in manifest:
        if rec["dataset"] == "failedqc":
            expected_by_sample[rec["run"]] = ("FAIL", rec["failure_truth"])
        elif rec["dataset"] in LINEAGE_DATASETS:
            # These panels were sequenced well enough to be given a lineage,
            # so a release-quality pipeline should pass them.
            expected_by_sample[rec["run"]] = ("PASS", "")

    rows = []
    for sample, (expected, reason) in expected_by_sample.items():
        if sample not in qc:
            continue
        observed = qc[sample]["qc_status"]
        rows.append(
            {
                "sample": sample,
                "dataset": qc[sample]["dataset"],
                "expected": expected,
                "observed": observed,
                "agrees": "yes" if observed == expected else "no",
                "completeness_pct": qc[sample]["completeness_pct"],
                "mean_depth": qc[sample]["mean_depth"],
                "pct_mapped": qc[sample]["pct_mapped"],
                "pipeline_reason": qc[sample]["qc_reason"],
                "expected_failure_mode": reason,
            }
        )

    out = outdir / "qc_detection.tsv"
    write_rows(rows, out)

    tp = sum(1 for r in rows if r["expected"] == "FAIL" and r["observed"] == "FAIL")
    fn = sum(1 for r in rows if r["expected"] == "FAIL" and r["observed"] == "PASS")
    tn = sum(1 for r in rows if r["expected"] == "PASS" and r["observed"] == "PASS")
    fp = sum(1 for r in rows if r["expected"] == "PASS" and r["observed"] == "FAIL")
    summary = {
        "bad_samples": tp + fn,
        "bad_samples_failed": tp,
        "sensitivity_pct": pct(tp, tp + fn),
        "good_samples": tn + fp,
        "good_samples_passed": tn,
        "specificity_pct": pct(tn, tn + fp),
    }
    print(f"\nqc: caught {tp}/{tp + fn} bad samples ({summary['sensitivity_pct']}%), "
          f"passed {tn}/{tn + fp} good samples ({summary['specificity_pct']}%)")
    return rows, summary


# --------------------------------------------------------------------------
# 4. outbreak structure
# --------------------------------------------------------------------------
def benchmark_outbreak(manifest, snp_path, qc_rows, outdir):
    """Do SNP distances separate the three known introductions?"""
    if not snp_path.exists():
        print("\noutbreak: no SNP distance table; was the pipeline run with the tree enabled?",
              file=sys.stderr)
        return [], {}

    introduction = {r["run"]: r["outbreak_truth"] for r in manifest if r["outbreak_truth"]}
    passed = {r["sample"] for r in qc_rows if r["qc_status"] == "PASS"}

    rows = []
    for rec in read_tsv(snp_path):
        a, b = rec["sample_1"], rec["sample_2"]
        if a not in introduction or b not in introduction:
            continue
        # A genome full of Ns looks close to everything, so restrict the
        # comparison to sequences that passed QC.
        if a not in passed or b not in passed:
            continue
        rows.append(
            {
                "sample_1": a,
                "sample_2": b,
                "introduction_1": introduction[a],
                "introduction_2": introduction[b],
                "same_introduction": "yes" if introduction[a] == introduction[b] else "no",
                "snp_distance": int(rec["snp_distance"]),
                "sites_compared": int(rec["sites_compared"]),
            }
        )

    out = outdir / "outbreak_snp_distances.tsv"
    write_rows(rows, out)

    within = [r["snp_distance"] for r in rows if r["same_introduction"] == "yes"]
    between = [r["snp_distance"] for r in rows if r["same_introduction"] == "no"]
    summary = {
        "pairs": len(rows),
        "within_introduction_pairs": len(within),
        "between_introduction_pairs": len(between),
        "within_median_snps": median(within),
        "between_median_snps": median(between),
        "within_mean_snps": f"{mean(within):.2f}" if within else "",
        "between_mean_snps": f"{mean(between):.2f}" if between else "",
    }
    if within and between:
        try:
            from scipy.stats import mannwhitneyu

            stat, p = mannwhitneyu(within, between, alternative="less")
            summary["mannwhitney_p"] = f"{p:.3g}"
        except ImportError:
            pass
    print(f"\noutbreak: median {summary['within_median_snps']} SNPs within an introduction, "
          f"{summary['between_median_snps']} between ({len(rows)} pairs)")
    return rows, summary


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def pct(numerator, denominator):
    return f"{100.0 * numerator / denominator:.1f}" if denominator else ""


def median(values):
    if not values:
        return ""
    ordered = sorted(values)
    mid = len(ordered) // 2
    return ordered[mid] if len(ordered) % 2 else (ordered[mid - 1] + ordered[mid]) / 2


def mean(values):
    return sum(values) / len(values) if values else 0.0


def write_rows(rows, path):
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"  wrote {path}")


# --------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------
def make_figures(lineage_rows, consensus_rows, qc_rows, outbreak_rows, figdir):
    figdir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"figure.dpi": 150, "font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False})

    if lineage_rows:
        counts = defaultdict(int)
        for r in lineage_rows:
            counts[r["relationship"]] += 1
        order = ["exact", "descendant", "ancestor", "mismatch", "unassigned"]
        labels = [o for o in order if counts[o]]
        values = [counts[o] for o in labels]
        colors = {"exact": "#2c7fb8", "descendant": "#7fcdbb", "ancestor": "#fdae61",
                  "mismatch": "#d7191c", "unassigned": "#999999"}
        fig, ax = plt.subplots(figsize=(5.2, 3.2))
        bars = ax.bar(labels, values, color=[colors[l] for l in labels])
        ax.bar_label(bars, padding=2)
        ax.set_ylabel("samples")
        ax.set_title("Pango call against the 2021 truth label\n(exact and descendant are correct)")
        ax.set_ylim(0, max(values) * 1.18)
        fig.tight_layout()
        fig.savefig(figdir / "fig1_lineage_accuracy.png")
        plt.close(fig)

    if consensus_rows:
        fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.2))
        mismatches = [r["mismatches"] for r in consensus_rows]
        axes[0].hist(mismatches, bins=range(0, max(mismatches) + 2), color="#2c7fb8",
                     edgecolor="white")
        axes[0].set_xlabel("mismatches against GenBank")
        axes[0].set_ylabel("genomes")
        axes[0].set_title("Consensus differences")
        by_dataset = defaultdict(list)
        for r in consensus_rows:
            by_dataset[r["dataset"]].append(float(r["identity_pct"] or 0))
        axes[1].boxplot(by_dataset.values(), tick_labels=list(by_dataset.keys()))
        axes[1].set_ylabel("identity to GenBank (%)")
        axes[1].set_title("Identity by dataset")
        fig.tight_layout()
        fig.savefig(figdir / "fig2_consensus_accuracy.png")
        plt.close(fig)

    if qc_rows:
        fig, ax = plt.subplots(figsize=(5.4, 3.4))
        for expected, color, marker in (("PASS", "#2c7fb8", "o"), ("FAIL", "#d7191c", "X")):
            xs = [float(r["completeness_pct"]) for r in qc_rows if r["expected"] == expected]
            ys = [max(float(r["mean_depth"]), 0.1) for r in qc_rows if r["expected"] == expected]
            ax.scatter(xs, ys, c=color, marker=marker, s=26, alpha=0.8,
                       label=f"expected {expected}")
        ax.set_yscale("log")
        ax.set_xlabel("genome completeness (% non-N)")
        ax.set_ylabel("mean depth (x)")
        ax.set_title("QC separation of good and bad samples")
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(figdir / "fig3_qc_detection.png")
        plt.close(fig)

    if outbreak_rows:
        within = [r["snp_distance"] for r in outbreak_rows if r["same_introduction"] == "yes"]
        between = [r["snp_distance"] for r in outbreak_rows if r["same_introduction"] == "no"]
        fig, ax = plt.subplots(figsize=(5.2, 3.4))
        ax.boxplot([within, between], tick_labels=[f"same\n(n={len(within)})",
                                              f"different\n(n={len(between)})"],
                   showfliers=False)
        for i, values in enumerate((within, between), start=1):
            jitter = [i + (hash(str(v)) % 100 - 50) / 500 for v in values]
            ax.scatter(jitter, values, s=7, alpha=0.25, color="#2c7fb8")
        ax.set_ylabel("pairwise SNP distance")
        ax.set_xlabel("introduction")
        ax.set_title("Outbreak structure recovered from consensus genomes")
        fig.tight_layout()
        fig.savefig(figdir / "fig4_outbreak_snps.png")
        plt.close(fig)
    print(f"  wrote figures to {figdir}")


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default="data/raw/manifest.tsv")
    ap.add_argument("--results", default="results")
    ap.add_argument("--truth-fasta", default="data/raw/truth/genbank_consensus.fa")
    ap.add_argument("--reference", default="data/raw/reference/NC_045512.2.fa")
    ap.add_argument("--outdir", default="results/benchmark")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    results = Path(args.results)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    manifest = read_tsv(args.manifest)
    qc_rows = read_tsv(results / "qc_summary.tsv")
    pangolin_rows = read_tsv(results / "pangolin" / "pangolin.csv", delimiter=",")
    nextclade_path = results / "nextclade" / "nextclade.tsv"
    nextclade_rows = read_tsv(nextclade_path) if nextclade_path.exists() else []
    consensus = read_fasta(results / "all_consensus.fa")

    print(f"benchmarking {len(qc_rows)} samples against {len(manifest)} manifest rows")

    lineage_rows, lineage_summary = benchmark_lineage(manifest, pangolin_rows, nextclade_rows, outdir)
    consensus_rows, consensus_summary = benchmark_consensus(
        manifest, consensus, args.truth_fasta, args.reference, outdir, args.threads
    )
    qc_detection_rows, qc_summary = benchmark_qc(manifest, qc_rows, outdir)
    outbreak_rows, outbreak_summary = benchmark_outbreak(
        manifest, results / "phylo" / "snp_distances.tsv", qc_rows, outdir
    )

    summary_path = outdir / "summary.tsv"
    with summary_path.open("w") as fh:
        fh.write("section\tmetric\tvalue\n")
        for section, block in (
            ("lineage", lineage_summary),
            ("consensus", consensus_summary),
            ("qc", qc_summary),
            ("outbreak", outbreak_summary),
        ):
            for key, value in block.items():
                fh.write(f"{section}\t{key}\t{value}\n")
    print(f"\nwrote {summary_path}")

    make_figures(lineage_rows, consensus_rows, qc_detection_rows, outbreak_rows,
                 outdir / "figures")


if __name__ == "__main__":
    main()
