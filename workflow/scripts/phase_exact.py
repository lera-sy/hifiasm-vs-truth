#!/usr/bin/env python3
"""Phasing errors by exact allele match, per stratum.

A difference between an assembly haplotype and a truth haplotype is a *phasing error*
when the assembly carries exactly the OTHER parent's allele there: same position,
same REF, same ALT as in the comparison of the two truth haplotypes (hets VCF).
This needs no interval padding and is robust to how a het-site track is drawn.

For each truth chromosome the assembly haplotype is fixed (--fixed, trio) or taken
from a hap_choice.tsv written by strata_stats.py (other modes).
Every difference is assigned to the stratum (make_strata.py BEDs) containing it.

Usage:
  phase_exact.py --strata DIR --hets-vcf HETS.vcf.gz --label L
      --cand hap1:CALLS.vcf.gz --cand hap2:CALLS.vcf.gz (--fixed hap1 | --choice CHOICE.tsv)
      --out OUT.tsv
"""
import argparse
import bisect
import gzip
import os
import sys
from collections import defaultdict

CATEGORIES = ["issues", "satellite", "segdup", "str", "rest"]


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_bed(path):
    iv = defaultdict(list)
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                f = line.split("\t")
                iv[f[0]].append((int(f[1]), int(f[2])))
    return {c: ([s for s, _ in sorted(v)], [e for _, e in sorted(v)]) for c, v in iv.items()}


def contains(idx, chrom, pos):
    if chrom not in idx:
        return False
    st, en = idx[chrom]
    k = bisect.bisect_right(st, pos) - 1
    return k >= 0 and pos < en[k]


def vcf_records(path):
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 5)
            yield f[0], int(f[1]), f[3], f[4].rstrip("\n")


def main(a):
    strata = {c: read_bed(os.path.join(a.strata, f"{c}.bed")) for c in CATEGORIES}
    hets = set(vcf_records(a.hets_vcf))
    choice = {}
    if a.choice:
        with open(a.choice) as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                choice[f[2]] = f[3]
    n = {c: [0, 0, 0] for c in CATEGORIES}  # diffs, exact other-parent allele, SNV among exact
    for spec in a.cand:
        hap, vcf = spec.split(":", 1)
        for rec in vcf_records(vcf):
            chrom, pos = rec[0], rec[1]
            if (a.fixed and hap != a.fixed) or (not a.fixed and choice.get(chrom) != hap):
                continue
            for c in CATEGORIES:
                if contains(strata[c], chrom, pos - 1):
                    n[c][0] += 1
                    if rec in hets:
                        n[c][1] += 1
                        if len(rec[2]) == 1 and len(rec[3]) == 1:
                            n[c][2] += 1
                    break
    with open(a.out, "w") as fh:
        fh.write("label\tcategory\tdiffs\tphasing_exact\tphasing_exact_snv\tphasing_share\n")
        tot = [0, 0, 0]
        for c in CATEGORIES:
            d, p, s = n[c]
            if c != "issues":
                tot = [tot[0] + d, tot[1] + p, tot[2] + s]
            fh.write(f"{a.label}\t{c}\t{d}\t{p}\t{s}\t{p / d:.4f}\n" if d else f"{a.label}\t{c}\t0\t0\t0\tNA\n")
        d, p, s = tot
        fh.write(f"{a.label}\tall_but_issues\t{d}\t{p}\t{s}\t{p / d:.4f}\n" if d else "")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--strata", required=True)
    p.add_argument("--hets-vcf", required=True)
    p.add_argument("--label", required=True)
    p.add_argument("--cand", action="append", required=True)
    p.add_argument("--fixed", default="")
    p.add_argument("--choice", default="")
    p.add_argument("--out", required=True)
    a = p.parse_args()
    if not a.fixed and not a.choice:
        sys.exit("give --fixed or --choice")
    sys.exit(main(a))
