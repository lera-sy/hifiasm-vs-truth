#!/usr/bin/env python3
"""Where do gaps and differences against the truth fall? (Phase 5)

For ONE truth haplotype and ONE assembly mode:
  - per truth chromosome, pick the assembly haplotype that represents this copy
    (--fixed for trio, where hap1 = paternal and hap2 = maternal; otherwise the
    haplotype with the fewest differences per Mb on that chromosome, which handles
    Hi-C, where hap1/hap2 are assigned per chromosome);
  - gaps = truth bases not covered by any primary alignment of that haplotype;
  - differences = paftools.js call variants of that haplotype on that chromosome.
Every gap base and difference is assigned to one stratum (see make_strata.py).
Differences that overlap a heterozygous site of the truth are reported separately:
there the assembly most likely carries the OTHER parent's allele (a phasing error),
which k-mer QV (Merqury) cannot see.

Usage:
  strata_stats.py --strata DIR --label L --window 1000000 \
     --cand hap1:ALN.paf.gz:CALLS.vcf.gz:PER_CHROM.tsv [--cand hap2:...] [--fixed hap1] \
     --out-cat CAT.tsv --out-win WIN.tsv --out-choice CHOICE.tsv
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
    for c in iv:
        iv[c].sort()
    return iv


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def overlap_len(a, b):
    """total overlap between two sorted, merged interval lists"""
    i = j = tot = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s < e:
            tot += e - s
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tot


def contains(starts, ends, pos):
    k = bisect.bisect_right(starts, pos) - 1
    return k >= 0 and pos < ends[k]


def main(a):
    strata = {c: read_bed(os.path.join(a.strata, f"{c}.bed")) for c in CATEGORIES}
    hets = read_bed(os.path.join(a.strata, "hets.bed"))
    chroms = sorted({c for s in strata.values() for c in s})
    lengths = {c: max(e for cat in CATEGORIES for _, e in strata[cat].get(c, [(0, 0)])) for c in chroms}
    het_idx = {c: ([s for s, _ in v], [e for _, e in v]) for c, v in hets.items()}
    cat_idx = {cat: {c: ([s for s, _ in v], [e for _, e in v]) for c, v in strata[cat].items()}
               for cat in CATEGORIES}

    cands = {}
    for spec in a.cand:
        hap, paf, vcf, per = spec.split(":", 3)
        cands[hap] = (paf, vcf, per)

    # --- which assembly haplotype represents each truth chromosome
    choice, names = {}, {}
    err = defaultdict(dict)
    for hap, (_, _, per) in cands.items():
        with open(per) as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                names[f[2]] = f[1]
                err[f[2]][hap] = float(f[11])
    for c in chroms:
        if a.fixed:
            choice[c] = a.fixed
        elif err.get(c):
            choice[c] = min(err[c], key=err[c].get)

    # --- coverage and differences of the chosen haplotype
    covered = defaultdict(list)
    diffs = defaultdict(list)
    for hap, (paf, vcf, _) in cands.items():
        with op(paf) as fh:
            for line in fh:
                f = line.split("\t")
                if choice.get(f[5]) != hap or "tp:A:P" not in line:
                    continue
                covered[f[5]].append((int(f[7]), int(f[8])))
        with op(vcf) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 5)
                if choice.get(f[0]) == hap:
                    diffs[f[0]].append(int(f[1]) - 1)

    stats = {cat: defaultdict(int) for cat in CATEGORIES}
    win = []
    W = a.window
    for c in chroms:
        cov = merge(covered.get(c, []))
        gaps = []
        prev = 0
        for s, e in cov:
            if s > prev:
                gaps.append([prev, s])
            prev = max(prev, e)
        if prev < lengths[c]:
            gaps.append([prev, lengths[c]])
        for cat in CATEGORIES:
            iv = [list(x) for x in strata[cat].get(c, [])]
            bp = sum(e - s for s, e in iv)
            g = overlap_len(gaps, iv)
            stats[cat]["bp"] += bp
            stats[cat]["gap_bp"] += g
            stats[cat]["covered_bp"] += bp - g
        hs, he = het_idx.get(c, ([], []))
        nwin = lengths[c] // W + 1
        w_err, w_het = [0] * nwin, [0] * nwin
        for p in diffs.get(c, []):
            for cat in CATEGORIES:
                st, en = cat_idx[cat].get(c, ([], []))
                if contains(st, en, p):
                    stats[cat]["diffs"] += 1
                    if contains(hs, he, p):
                        stats[cat]["diffs_at_het"] += 1
                    break
            w_err[p // W] += 1
            if contains(hs, he, p):
                w_het[p // W] += 1
        sat = strata["satellite"].get(c, [])
        for i in range(nwin):
            ws, we = i * W, min((i + 1) * W, lengths[c])
            if we <= ws:
                continue
            wc = overlap_len(cov, [[ws, we]])
            wsat = overlap_len([list(x) for x in sat], [[ws, we]])
            win.append([a.label, names.get(c, c), c, ws, we, choice.get(c, "NA"),
                        wc, w_err[i], w_het[i], wsat])

    with open(a.out_cat, "w") as fh:
        fh.write("label\tcategory\tbp\tgap_bp\tgap_frac\tcovered_bp\tdiffs\tdiffs_at_het\t"
                 "diffs_per_mb\tphasing_like_per_mb\tother_per_mb\n")
        for cat in CATEGORIES + ["all_but_issues"]:
            if cat == "all_but_issues":
                s = defaultdict(int)
                for c2 in CATEGORIES[1:]:
                    for k, v in stats[c2].items():
                        s[k] += v
            else:
                s = stats[cat]
            cov_mb = s["covered_bp"] / 1e6
            d, h = s["diffs"], s["diffs_at_het"]
            fh.write("\t".join(map(str, [
                a.label, cat, s["bp"], s["gap_bp"],
                f"{s['gap_bp'] / s['bp']:.5g}" if s["bp"] else "NA",
                s["covered_bp"], d, h,
                f"{d / cov_mb:.4g}" if cov_mb else "NA",
                f"{h / cov_mb:.4g}" if cov_mb else "NA",
                f"{(d - h) / cov_mb:.4g}" if cov_mb else "NA",
            ])) + "\n")
    with open(a.out_win, "w") as fh:
        fh.write("label\tchrom\taccession\tstart\tend\thap\tcovered_bp\tdiffs\tdiffs_at_het\tsatellite_bp\n")
        for r in win:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(a.out_choice, "w") as fh:
        fh.write("label\tchrom\taccession\tchosen_hap\t" + "\t".join(f"{h}_per_mb" for h in sorted(cands)) + "\n")
        for c in chroms:
            fh.write("\t".join([a.label, names.get(c, c), c, choice.get(c, "NA")] +
                               [str(err[c].get(h, "NA")) for h in sorted(cands)]) + "\n")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--strata", required=True)
    p.add_argument("--label", required=True)
    p.add_argument("--window", type=int, default=1_000_000)
    p.add_argument("--cand", action="append", required=True)
    p.add_argument("--fixed", default="")
    p.add_argument("--out-cat", required=True)
    p.add_argument("--out-win", required=True)
    p.add_argument("--out-choice", required=True)
    sys.exit(main(p.parse_args()))
