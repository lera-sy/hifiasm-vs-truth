#!/usr/bin/env python3
"""Summarise one assembly-haplotype vs truth-haplotype alignment.

Usage:
  truth_summary.py ALN.paf.gz CALLS.vcf.gz CHROM_NAMES.tsv LABEL OUT_PER_CHROM.tsv OUT_TOTAL.tsv

From the PAF (minimap2 -cx asm5 --cs), using primary alignments only:
  - covered_bp: truth bases covered by at least one primary alignment (union of intervals)
  - aligned_bp / mismatch+indel edit distance (NM) -> alignment identity
  - n_alignments: number of primary alignment blocks (more blocks = more breaks)
From the paftools.js call VCF: SNVs and indels between assembly and truth.

For a matched pair (e.g. trio hap1 vs truth paternal) these differences are assembly
errors; for an unmatched pair they also include real heterozygous differences.
"""
import gzip
import sys
from collections import defaultdict


def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def merge_len(intervals):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s
    return total


def read_names(path):
    names = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] and not f[0].lower().startswith("genbank"):
                names[f[0]] = f[1] or f[0]
    return names


def main(paf, vcf, names_tsv, label, out_chrom, out_total):
    names = read_names(names_tsv)
    tlen = {}
    ivs = defaultdict(list)
    aligned = defaultdict(int)
    nm = defaultdict(int)
    blocks = defaultdict(int)
    with open_any(paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tags = dict(t.split(":", 2)[0::2] for t in f[12:] if t.count(":") >= 2)
            if tags.get("tp") != "P":
                continue
            t, tl, ts, te, blen = f[5], int(f[6]), int(f[7]), int(f[8]), int(f[10])
            tlen[t] = tl
            ivs[t].append((ts, te))
            aligned[t] += blen
            nm[t] += int(tags.get("NM", 0))
            blocks[t] += 1

    snv = defaultdict(int)
    indel = defaultdict(int)
    with open_any(vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            ref, alts = f[3], f[4].split(",")
            if all(len(a) == len(ref) == 1 for a in alts):
                snv[f[0]] += 1
            else:
                indel[f[0]] += 1

    cols = ["label", "chrom", "accession", "truth_bp", "covered_bp", "covered_frac",
            "aligned_bp", "identity", "n_alignments", "snv", "indel", "errors_per_mb"]
    rows = []
    for t in sorted(tlen, key=lambda x: names.get(x, x)):
        cov = merge_len(ivs[t])
        err = snv[t] + indel[t]
        rows.append([label, names.get(t, t), t, tlen[t], cov, cov / tlen[t],
                     aligned[t], 1 - nm[t] / aligned[t] if aligned[t] else 0,
                     blocks[t], snv[t], indel[t], err / (cov / 1e6) if cov else 0])
    with open(out_chrom, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in r) + "\n")

    tot_truth = sum(r[3] for r in rows)
    tot_cov = sum(r[4] for r in rows)
    tot_al = sum(r[6] for r in rows)
    tot_nm = sum(nm.values())
    tot_snv, tot_indel = sum(r[9] for r in rows), sum(r[10] for r in rows)
    with open(out_total, "w") as fh:
        fh.write("\t".join(["label", "truth_bp_hit", "covered_bp", "aligned_bp", "identity",
                            "n_alignments", "snv", "indel", "errors_per_mb"]) + "\n")
        fh.write("\t".join(map(str, [
            label, tot_truth, tot_cov, tot_al,
            f"{1 - tot_nm / tot_al:.6g}" if tot_al else 0,
            sum(r[8] for r in rows), tot_snv, tot_indel,
            f"{(tot_snv + tot_indel) / (tot_cov / 1e6):.4g}" if tot_cov else 0,
        ])) + "\n")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 7:
        print(__doc__)
        sys.exit(1)
    sys.exit(main(*sys.argv[1:]))
