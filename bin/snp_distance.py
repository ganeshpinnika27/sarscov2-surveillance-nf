#!/usr/bin/env python3
"""Pairwise SNP distances from a whole-genome alignment.

Positions where either sequence is N, a gap or an ambiguity code are skipped
for that pair, so a sequence with patchy coverage does not look distant just
because it is incomplete. The number of compared sites is reported alongside
each distance so a small comparison is visible rather than hidden.
"""
import argparse
from itertools import combinations

VALID = set("ACGT")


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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    records = read_fasta(args.alignment)
    names = sorted(records)
    lengths = {len(s) for s in records.values()}
    if len(lengths) > 1:
        raise SystemExit(f"alignment is ragged: sequence lengths {sorted(lengths)}")

    with open(args.out, "w") as fh:
        fh.write("sample_1\tsample_2\tsnp_distance\tsites_compared\n")
        for a, b in combinations(names, 2):
            sa, sb = records[a], records[b]
            snps = compared = 0
            for base_a, base_b in zip(sa, sb):
                if base_a in VALID and base_b in VALID:
                    compared += 1
                    if base_a != base_b:
                        snps += 1
            fh.write(f"{a}\t{b}\t{snps}\t{compared}\n")

    print(f"{len(names)} sequences, {len(names) * (len(names) - 1) // 2} pairs")


if __name__ == "__main__":
    main()
