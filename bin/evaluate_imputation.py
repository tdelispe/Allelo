#!/usr/bin/env python3
"""Score imputed genotypes against the hidden truth at the masked cells.

Methods compared: Beagle (GT for concordance, DS for dosage r2) and the naive baseline
(PLINK --fill-missing-a2, hard calls). Accuracy is reported per minor-allele-frequency bin
(MAF taken from the reference panel), per super-population and overall.
Also writes the compact per-cell matrices and per-site tables used by the report.
"""

import argparse
import collections
import gzip
import math

MAF_BINS = [(0.0, 0.02, "0.00-0.02"), (0.02, 0.05, "0.02-0.05"), (0.05, 0.10, "0.05-0.10"),
            (0.10, 0.20, "0.10-0.20"), (0.20, 0.51, "0.20-0.50")]
MISSING = 255


def maf_bin(maf):
    for low, high, label in MAF_BINS:
        if low <= maf < high:
            return label
    return MAF_BINS[-1][2]


def read_vcf(path, want_ds=False):
    samples, keys, calls, doses = None, [], [], []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = fields[9:]
                continue
            fmt = fields[8].split(":")
            gt_i = fmt.index("GT")
            ds_i = fmt.index("DS") if want_ds and "DS" in fmt else None
            row, drow = bytearray(), []
            for cell in fields[9:]:
                parts = cell.split(":")
                alleles = parts[gt_i].replace("|", "/").split("/")
                call = MISSING if "." in alleles else sum(int(a) > 0 for a in alleles)
                row.append(call)
                if want_ds:
                    drow.append(float(parts[ds_i]) if ds_i is not None and parts[ds_i] != "." else None)
            keys.append((fields[0], int(fields[1]), fields[3], fields[4]))
            calls.append(row)
            doses.append(drow)
    return samples, keys, calls, doses


def align(keys):
    """Map (chrom, pos, ref, alt) to (row, flipped) so swapped REF/ALT coding is handled."""
    index = {}
    for i, (chrom, pos, ref, alt) in enumerate(keys):
        index[(chrom, pos, ref, alt)] = (i, False)
        index.setdefault((chrom, pos, alt, ref), (i, True))
    return index


class Accumulator:
    def __init__(self):
        self.n = self.concordant = 0
        self.sx = self.sy = self.sxx = self.syy = self.sxy = 0.0

    def add(self, truth, hard, dose):
        self.n += 1
        self.concordant += truth == hard
        self.sx += truth
        self.sy += dose
        self.sxx += truth * truth
        self.syy += dose * dose
        self.sxy += truth * dose

    def r2(self):
        if self.n < 2:
            return math.nan
        cov = self.sxy - self.sx * self.sy / self.n
        varx = self.sxx - self.sx ** 2 / self.n
        vary = self.syy - self.sy ** 2 / self.n
        if varx <= 1e-12:
            return math.nan
        # A constant prediction carries no information about the truth: r2 is 0 by convention.
        return cov * cov / (varx * vary) if vary > 1e-12 else 0.0


def fmt(value):
    return "NA" if value != value else f"{value:.4f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--masked", required=True)
    parser.add_argument("--beagle", required=True)
    parser.add_argument("--naive", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--sample-groups", required=True)
    parser.add_argument("--region", required=True)
    parser.add_argument("--scenario", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    groups = {}
    with open(args.sample_groups) as handle:
        next(handle)
        for line in handle:
            sample, pop, _ = line.rstrip("\n").split("\t")
            groups[sample] = pop

    t_samples, t_keys, t_calls, _ = read_vcf(args.truth)
    m_samples, m_keys, m_calls, _ = read_vcf(args.masked)
    b_samples, b_keys, b_calls, b_doses = read_vcf(args.beagle, want_ds=True)
    n_samples, n_keys, n_calls, _ = read_vcf(args.naive)
    r_samples, r_keys, r_calls, _ = read_vcf(args.reference)

    m_index, b_index, n_index = align(m_keys), align(b_keys), align(n_keys)
    b_col = {s: i for i, s in enumerate(b_samples)}
    n_col = {s: i for i, s in enumerate(n_samples)}
    m_col = {s: i for i, s in enumerate(m_samples)}
    pops = sorted(set(groups.values()))
    r_pop = [groups[s] for s in r_samples]
    ref_index = align(r_keys)

    accumulators = collections.defaultdict(Accumulator)
    matrix = {s: [[], [], [], []] for s in t_samples}
    site_rows = []

    for i, key in enumerate(t_keys):
        truth_row = t_calls[i]
        r_row, r_flip = ref_index[key]
        alt_counts, totals = collections.Counter(), collections.Counter()
        for call, pop in zip(r_calls[r_row], r_pop):
            alt_counts[pop] += (2 - call if r_flip else call)
            totals[pop] += 2
        af = sum(alt_counts.values()) / sum(totals.values())
        maf = min(af, 1 - af)
        label = maf_bin(maf)

        mi, _ = m_index[key]
        bi, bflip = b_index[key]
        ni, nflip = n_index[key]
        typed = any(c != MISSING for c in m_calls[mi])
        site_rows.append((i, *key, f"{maf:.4f}", label, int(typed),
                          *[f"{alt_counts[p] / totals[p]:.4f}" for p in pops]))

        for s_idx, sample in enumerate(t_samples):
            truth = truth_row[s_idx]
            observed = m_calls[mi][m_col[sample]]
            b_call = b_calls[bi][b_col[sample]]
            b_dose = b_doses[bi][b_col[sample]]
            n_call = n_calls[ni][n_col[sample]]
            if bflip:
                b_call = 2 - b_call
                b_dose = None if b_dose is None else 2 - b_dose
            if nflip:
                n_call = 2 - n_call
            if b_dose is None:
                b_dose = float(b_call)
            cells = matrix[sample]
            cells[0].append(str(truth))
            cells[1].append("." if observed == MISSING else str(observed))
            cells[2].append(str(b_call))
            cells[3].append(str(n_call))
            if observed != MISSING:
                continue
            pop = groups[sample]
            for method, hard, dose in (("beagle", b_call, b_dose), ("naive", n_call, float(n_call))):
                for scope in (("overall", "all"), ("maf_bin", label), ("superpopulation", pop)):
                    accumulators[(method, *scope)].add(truth, hard, dose)

    for scope_name, out_name in (("maf_bin", "accuracy_by_maf"), ("superpopulation", "accuracy_by_population"),
                                 ("overall", "accuracy_overall")):
        with open(f"{args.prefix}.{out_name}.tsv", "w") as out:
            out.write("region\tscenario\tmethod\t{}\tmasked_cells\tconcordance\tdosage_r2\n".format(
                {"maf_bin": "maf_bin", "superpopulation": "superpopulation", "overall": "scope"}[scope_name]))
            for (method, scope, value), acc in sorted(accumulators.items()):
                if scope == scope_name:
                    out.write(f"{args.region}\t{args.scenario}\t{method}\t{value}\t{acc.n}\t"
                              f"{fmt(acc.concordant / acc.n)}\t{fmt(acc.r2())}\n")

    with open(f"{args.prefix}.sites.tsv", "w") as out:
        out.write("index\tchrom\tpos\tref\talt\tmaf\tmaf_bin\ttyped\t" + "\t".join(f"af_{p}" for p in pops) + "\n")
        for row in site_rows:
            out.write("\t".join(map(str, row)) + "\n")
    with gzip.open(f"{args.prefix}.matrix.tsv.gz", "wt") as out:
        out.write("sample\tsuperpopulation\ttruth\tobserved\tbeagle\tnaive\n")
        for sample in t_samples:
            out.write(f"{sample}\t{groups[sample]}\t" + "\t".join("".join(c) for c in matrix[sample]) + "\n")


if __name__ == "__main__":
    main()
