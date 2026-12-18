#!/usr/bin/env python3
"""Annotation tracks for a truth haplotype WITHOUT published annotation (KSA001),
made with simple, reproducible rules; also run on HG002 to compare with the official tracks.

All output is in the FASTA's own (accession) coordinates, 0-based half-open BED.
  satellite  tandem-repeat arrays (TRF, any period) merged with gaps <= --sat-gap,
             kept if >= --sat-min bp  (centromeric alpha satellite, HSat1-3, bSat ...)
  segdup     multi-copy sequence: regions covered by 31-mers that occur >1x in this
             haplotype (from meryl), merged with gaps <= --dup-gap, kept if >= --dup-min bp
  str        homopolymers >= --hp-min bp (the official HG002 'mnr10' track's definition)
  issues     N runs (+/- --n-pad) and truth k-mers absent from the child's own HiFi reads
             (+/- --err-pad): places where the truth itself is doubtful
  hets       SNVs/indels between the two truth haplotypes (paftools call), REF span

Usage:
  derive_tracks.py --fasta REF.fa.gz --trf TRF.ngs --dups DUPS.bed --hets-vcf CALLS.vcf.gz
      [--unsupported ERR.bed] --outdir DIR
"""
import argparse
import gzip
import os
import re
import sys
from collections import defaultdict


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def merge(iv, gap=0):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + gap:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def read_fasta(path):
    name, chunks = None, []
    with op(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def read_trf(path):
    """TRF -ngs: '@header' lines, then '1-based-start end period ...' lines."""
    iv = defaultdict(list)
    name = None
    with op(path) as fh:
        for line in fh:
            if line.startswith("@"):
                name = line[1:].split()[0]
            elif line.strip() and name:
                f = line.split()
                iv[name].append((int(f[0]) - 1, int(f[1])))
    return iv


def read_bed3(path):
    iv = defaultdict(list)
    if path and os.path.exists(path):
        with op(path) as fh:
            for line in fh:
                if line.startswith(("#", "track", "browser")) or not line.strip():
                    continue
                f = line.split()
                try:
                    iv[f[0]].append((int(f[1]), int(f[2])))
                except (IndexError, ValueError):
                    continue
    return iv


def read_vcf_spans(path):
    iv = defaultdict(list)
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 5)
            s = int(f[1]) - 1
            iv[f[0]].append((s, s + max(1, len(f[3]))))
    return iv


def write(path, iv, order):
    tot = 0
    with open(path, "w") as fh:
        for c in order:
            for s, e in iv.get(c, []):
                fh.write(f"{c}\t{s}\t{e}\n")
                tot += e - s
    return tot


def main(a):
    os.makedirs(a.outdir, exist_ok=True)
    hp = re.compile(r"A{%d,}|C{%d,}|G{%d,}|T{%d,}" % ((a.hp_min,) * 4))
    nrun = re.compile(r"N+")
    lengths, strs, ns = {}, {}, {}
    for name, seq in read_fasta(a.fasta):
        seq = seq.upper()
        lengths[name] = len(seq)
        strs[name] = [[m.start(), m.end()] for m in hp.finditer(seq)]
        ns[name] = [[m.start(), m.end()] for m in nrun.finditer(seq)]
    order = list(lengths)

    def clip(iv, c):
        return [[max(0, s), min(lengths[c], e)] for s, e in iv if min(lengths[c], e) > max(0, s)]

    trf = read_trf(a.trf)
    sat = {c: [x for x in clip(merge(trf.get(c, []), a.sat_gap), c) if x[1] - x[0] >= a.sat_min] for c in order}
    dups = read_bed3(a.dups)
    sd = {c: [x for x in clip(merge(dups.get(c, []), a.dup_gap), c) if x[1] - x[0] >= a.dup_min] for c in order}
    err = read_bed3(a.unsupported)
    issues = {}
    for c in order:
        iv = [(s - a.n_pad, e + a.n_pad) for s, e in ns[c]]
        iv += [(s - a.err_pad, e + a.err_pad) for s, e in err.get(c, [])]
        issues[c] = merge(clip(iv, c))
    hets = {c: merge(v) for c, v in read_vcf_spans(a.hets_vcf).items()}

    summary = {
        "satellite": write(os.path.join(a.outdir, "satellite.bed"), sat, order),
        "segdup": write(os.path.join(a.outdir, "segdup.bed"), sd, order),
        "str": write(os.path.join(a.outdir, "str.bed"), {c: merge(v) for c, v in strs.items()}, order),
        "issues": write(os.path.join(a.outdir, "issues.bed"), issues, order),
        "n_bp": sum(e - s for v in ns.values() for s, e in v),
    }
    nh = 0
    with open(os.path.join(a.outdir, "hets.bed"), "w") as fh:
        for c in order:
            for s, e in hets.get(c, []):
                fh.write(f"{c}\t{s}\t{e}\n")
                nh += 1
    summary["het_sites"] = nh
    with open(os.path.join(a.outdir, "tracks_summary.tsv"), "w") as fh:
        fh.write("track\tvalue\n")
        for k, v in summary.items():
            fh.write(f"{k}\t{v}\n")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--fasta", required=True)
    p.add_argument("--trf", required=True)
    p.add_argument("--dups", required=True)
    p.add_argument("--hets-vcf", required=True)
    p.add_argument("--unsupported", default="")
    p.add_argument("--outdir", required=True)
    p.add_argument("--sat-gap", type=int, default=1000)
    p.add_argument("--sat-min", type=int, default=10000)
    p.add_argument("--dup-gap", type=int, default=200)
    p.add_argument("--dup-min", type=int, default=1000)
    p.add_argument("--hp-min", type=int, default=10)
    p.add_argument("--n-pad", type=int, default=10000)
    p.add_argument("--err-pad", type=int, default=500)
    sys.exit(main(p.parse_args()))
