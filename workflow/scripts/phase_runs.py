#!/usr/bin/env python3
"""Do trio and Hi-C disagree with the reference at the SAME het sites, in the same blocks?

Walk along each truth chromosome over its heterozygous SNVs (from the truth-vs-truth
comparison) that lie in assembly-covered, non-satellite, non-issue sequence. For each
mode, every such site is either
  1  the assembly carries exactly the other parent's base (phasing difference)
  0  the assembly carries this haplotype's base (no difference at that site)
Sites where the assembly has a third base, or is not covered, are skipped for that mode.
A *block* is a run of >= --min-run consecutive 1s (consecutive in het-site order, among
sites scored in that mode). If the reference swapped parents over a stretch, both modes
show a block there, with the same first and last het site.

Outputs:
  OUT.summary.tsv  per mode: sites scored, differences, share, differences inside blocks,
                   number of blocks
  OUT.shared.tsv   per block of mode A: overlapping block in mode B, and whether both
                   breakpoints match within --tol het sites
  OUT.<mode>.blocks.bed
Usage:
  phase_runs.py --hets-vcf HETS.vcf.gz --strata DIR --out PREFIX [--min-run 5] [--tol 1]
     --mode trio:hap1=CALLS.vcf.gz,PAF.gz:fixed=hap1
     --mode hic:hap1=CALLS.vcf.gz,PAF.gz;hap2=CALLS.vcf.gz,PAF.gz:choice=CHOICE.tsv
"""
import argparse
import bisect
import gzip
import os
import sys
from collections import defaultdict


def op(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_bed(path):
    iv = defaultdict(list)
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                f = line.split("\t")
                iv[f[0]].append((int(f[1]), int(f[2])))
    return {c: ([s for s, _ in sorted(v)], [e for _, e in sorted(v)]) for c, v in iv.items()}


def inside(idx, c, p):
    if c not in idx:
        return False
    st, en = idx[c]
    k = bisect.bisect_right(st, p) - 1
    return k >= 0 and p < en[k]


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def parse_mode(spec):
    name, haps, sel = spec.split(":", 2)
    files = {}
    for part in haps.split(";"):
        h, fs = part.split("=", 1)
        vcf, paf = fs.split(",")
        files[h] = (vcf, paf)
    kind, val = sel.split("=", 1)
    return name, files, kind, val


def main(a):
    excl = [read_bed(os.path.join(a.strata, f"{c}.bed")) for c in ("issues", "satellite")]
    hets = defaultdict(dict)  # chrom -> pos0 -> (ref, alt)
    with op(a.hets_vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 5)
            r, alt = f[3], f[4].rstrip("\n")
            if len(r) == 1 and len(alt) == 1:
                p = int(f[1]) - 1
                if not any(inside(x, f[0], p) for x in excl):
                    hets[f[0]][p] = (r, alt)
    sites = {c: sorted(d) for c, d in hets.items()}

    modes = [parse_mode(s) for s in a.mode]
    state = {}  # mode -> chrom -> {pos0: 0/1}
    for name, files, kind, val in modes:
        choice = {}
        if kind == "choice":
            with open(val) as fh:
                next(fh)
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    choice[f[2]] = f[3]
        use = (lambda c, h: h == val) if kind == "fixed" else (lambda c, h: choice.get(c) == h)
        cov = defaultdict(list)
        diff = defaultdict(dict)
        for h, (vcf, paf) in files.items():
            with op(paf) as fh:
                for line in fh:
                    f = line.split("\t")
                    if "tp:A:P" in line and use(f[5], h):
                        cov[f[5]].append((int(f[7]), int(f[8])))
            with op(vcf) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.split("\t", 5)
                    if use(f[0], h):
                        diff[f[0]][int(f[1]) - 1] = (f[3], f[4].rstrip("\n"))
        st = {}
        for c, ps in sites.items():
            m = merge(cov.get(c, []))
            ms, me = [x[0] for x in m], [x[1] for x in m]
            d = {}
            for p in ps:
                k = bisect.bisect_right(ms, p) - 1
                if k < 0 or p >= me[k]:
                    continue
                got = diff.get(c, {}).get(p)
                if got is None:
                    d[p] = 0
                elif got == hets[c][p]:
                    d[p] = 1
            st[c] = d
        state[name] = st

    blocks = {}
    with open(a.out + ".summary.tsv", "w") as fh:
        fh.write("mode\tsites_scored\tdifferences\tshare\tdiff_in_blocks\tblocks\tblock_sites_median\n")
        for name in state:
            bl = []
            n = k = 0
            for c in sorted(state[name]):
                d = state[name][c]
                ps = sorted(d)
                run = []
                for p in ps + [None]:
                    if p is not None:
                        n += 1
                        k += d[p]
                    if p is not None and d[p] == 1:
                        run.append(p)
                    else:
                        if len(run) >= a.min_run:
                            bl.append((c, run[0], run[-1] + 1, len(run)))
                        run = []
            blocks[name] = bl
            inb = sum(b[3] for b in bl)
            med = sorted(b[3] for b in bl)[len(bl) // 2] if bl else 0
            fh.write(f"{name}\t{n}\t{k}\t{k / n if n else 0:.5f}\t{inb}\t{len(bl)}\t{med}\n")
            with open(f"{a.out}.{name}.blocks.bed", "w") as bf:
                for c, s, e, m in bl:
                    bf.write(f"{c}\t{s}\t{e}\t{m}\n")

    names = list(blocks)
    with open(a.out + ".shared.tsv", "w") as fh:
        fh.write("mode_a\tmode_b\tblocks_a\toverlapping_b\tsame_breakpoints\tsites_in_a\tsites_in_a_also_diff_in_b\n")
        for i, A in enumerate(names):
            for B in names:
                if A == B:
                    continue
                byc = defaultdict(list)
                for b in blocks[B]:
                    byc[b[0]].append(b)
                ov = same = sa = sb = 0
                for c, s, e, m in blocks[A]:
                    idx = sites[c]
                    hit = [b for b in byc[c] if b[1] < e and s < b[2]]
                    if hit:
                        ov += 1
                        # breakpoints in het-site index units
                        ia, ja = bisect.bisect_left(idx, s), bisect.bisect_left(idx, e - 1)
                        for b in hit:
                            ib, jb = bisect.bisect_left(idx, b[1]), bisect.bisect_left(idx, b[2] - 1)
                            if abs(ia - ib) <= a.tol and abs(ja - jb) <= a.tol:
                                same += 1
                                break
                    db = state[B].get(c, {})
                    for p in idx[bisect.bisect_left(idx, s):bisect.bisect_left(idx, e)]:
                        if state[A][c].get(p) == 1:
                            sa += 1
                            sb += db.get(p, 0) == 1
                fh.write(f"{A}\t{B}\t{len(blocks[A])}\t{ov}\t{same}\t{sa}\t{sb}\n")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--hets-vcf", required=True)
    p.add_argument("--strata", required=True)
    p.add_argument("--mode", action="append", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-run", type=int, default=5)
    p.add_argument("--tol", type=int, default=1)
    sys.exit(main(p.parse_args()))
