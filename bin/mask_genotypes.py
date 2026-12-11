#!/usr/bin/env python3
"""Hide genotypes of a phased target VCF to build an imputation validation set.

Scenarios:
  random  every genotype call is hidden independently with probability --fraction; one site
          is held out entirely so that Beagle runs in imputation mode and reports dosages (DS/GP)
  array   only a sparse set of common sites (--keep-fraction of all sites) is kept; all other
          sites are hidden for every sample, mimicking a genotyping array

Outputs (genotypes are written unphased so that the phase of the truth is not disclosed):
  <prefix>.masked.vcf.gz  all sites, hidden calls set to ./.
  <prefix>.typed.vcf.gz   input for the imputation tool: all sites (random) or the kept sites (array)
  <prefix>.mask_summary.tsv
"""

import argparse
import gzip
import random


def parse_dosage(field):
    alleles = field.split(":")[0].replace("|", "/").split("/")
    if "." in alleles:
        return None
    return sum(int(a) > 0 for a in alleles)


def unphased(field):
    alleles = sorted(field.split(":")[0].replace("|", "/").split("/"))
    return "/".join(alleles)


def site_maf(path):
    mafs = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")[9:]
            doses = [d for d in map(parse_dosage, fields) if d is not None]
            af = sum(doses) / (2 * len(doses)) if doses else 0.0
            mafs.append(min(af, 1 - af))
    return mafs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--scenario", choices=["random", "array"], required=True)
    parser.add_argument("--fraction", type=float, default=0.10)
    parser.add_argument("--keep-fraction", type=float, default=0.05)
    parser.add_argument("--array-min-maf", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    rng = random.Random(args.seed)
    mafs = site_maf(args.vcf)
    if args.scenario == "array":
        candidates = [i for i, m in enumerate(mafs) if m >= args.array_min_maf]
        n_keep = min(len(candidates), max(1, round(args.keep_fraction * len(mafs))))
        typed_sites = set(rng.sample(candidates, n_keep))
    else:
        typed_sites = set(range(len(mafs))) - {len(mafs) // 2}

    n_sites = n_typed = n_cells = n_masked = 0
    with gzip.open(args.vcf, "rt") as src, \
            gzip.open(f"{args.prefix}.masked.vcf.gz", "wt") as masked, \
            gzip.open(f"{args.prefix}.typed.vcf.gz", "wt") as typed:
        index = -1
        for line in src:
            if line.startswith("#"):
                masked.write(line)
                typed.write(line)
                continue
            index += 1
            fields = line.rstrip("\n").split("\t")
            site_kept = index in typed_sites
            calls = []
            for field in fields[9:]:
                n_cells += 1
                if site_kept and (args.scenario == "array" or rng.random() >= args.fraction):
                    calls.append(unphased(field))
                else:
                    calls.append("./.")
                    n_masked += 1
            row = "\t".join(fields[:8] + ["GT"] + calls) + "\n"
            masked.write(row)
            if site_kept:
                typed.write(row)
                n_typed += 1
            n_sites += 1

    with open(f"{args.prefix}.mask_summary.tsv", "w") as out:
        out.write("scenario\tsites\ttyped_sites\tcells\tmasked_cells\tmasked_fraction\n")
        out.write(f"{args.scenario}\t{n_sites}\t{n_typed}\t{n_cells}\t{n_masked}\t{n_masked / n_cells:.4f}\n")


if __name__ == "__main__":
    main()
