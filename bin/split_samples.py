#!/usr/bin/env python3
"""Split VCF samples into a reference panel and a target set, stratified by super-population."""

import argparse
import collections
import gzip
import random


def vcf_samples(path):
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
    raise SystemExit(f"no #CHROM header found in {path}")


def read_superpopulations(path):
    with open(path) as handle:
        header = handle.readline().split()
        sample_col = header.index("SampleID")
        pop_col = header.index("Superpopulation")
        return {f[sample_col]: f[pop_col] for f in (line.split() for line in handle) if f}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--target-fraction", type=float, default=0.1)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    superpop = read_superpopulations(args.metadata)
    groups = collections.defaultdict(list)
    for sample in vcf_samples(args.vcf):
        groups[superpop[sample]].append(sample)

    rng = random.Random(args.seed)
    reference, target = [], []
    summary = []
    for pop in sorted(groups):
        members = sorted(groups[pop])
        rng.shuffle(members)
        n_target = max(1, round(args.target_fraction * len(members)))
        target += members[:n_target]
        reference += members[n_target:]
        summary.append((pop, len(members), len(members) - n_target, n_target))

    with open(f"{args.prefix}.reference.txt", "w") as out:
        out.write("\n".join(sorted(reference)) + "\n")
    with open(f"{args.prefix}.target.txt", "w") as out:
        out.write("\n".join(sorted(target)) + "\n")
    with open(f"{args.prefix}.split_summary.tsv", "w") as out:
        out.write("superpopulation\ttotal\treference\ttarget\n")
        for row in summary:
            out.write("\t".join(map(str, row)) + "\n")
    with open(f"{args.prefix}.sample_groups.tsv", "w") as out:
        out.write("sample\tsuperpopulation\tset\n")
        for sample in sorted(reference):
            out.write(f"{sample}\t{superpop[sample]}\treference\n")
        for sample in sorted(target):
            out.write(f"{sample}\t{superpop[sample]}\ttarget\n")


if __name__ == "__main__":
    main()
