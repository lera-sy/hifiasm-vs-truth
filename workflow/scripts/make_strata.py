#!/usr/bin/env python3
"""Build non-overlapping genome strata for ONE truth haplotype, in the truth FASTA's
accession coordinates.

Usage:
  make_strata.py --names NAMES.tsv --fai REF.fa.gz.fai --hap PATERNAL|MATERNAL \
      --censat CENSAT.bed --segdup SD.bed --str MNR10.bed --hets HETS.bed \
      [--issues ISSUES.bed] --outdir DIR

Annotation files use names like chr1_PATERNAL; rows of the other haplotype are ignored.
Categories are assigned in priority order, so every base belongs to exactly one:
  issues    regions flagged as low-confidence in the truth itself (optional)
  satellite centromeric / satellite arrays (cenSat, except 'ct' transition regions)
  segdup    segmental duplications
  str       homopolymers and microsatellites >= 10 bp
  rest      everything else ("easy" genome)
Writes DIR/{issues,satellite,segdup,str,rest,hets}.bed and DIR/summary.tsv.
"""
import argparse
import os
import sys
from collections import defaultdict

CATEGORIES = ["issues", "satellite", "segdup", "str", "rest"]


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def subtract(a, b):
    """a minus b; both merged and sorted."""
    out, j = [], 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] <= cur:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur:
                out.append([cur, b[k][0]])
            cur = max(cur, b[k][1])
            k += 1
        if cur < e:
            out.append([cur, e])
    return out


def read_names(path, hap):
    """accession -> annotation chromosome name (e.g. chr1_PATERNAL)."""
    m = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or f[0].lower().startswith("genbank") or not f[1]:
                continue
            name = f[1]
            if name in ("MT", "M", "chrM", "chrMT"):
                name = "M"
            base = name if name.startswith("chr") else f"chr{name}"
            m[f[0]] = f"{base}_{hap}"
    return m


def read_bed(path, keep, name_filter=None):
    """chrom name -> merged intervals, for chromosomes in `keep` only."""
    iv = defaultdict(list)
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] not in keep:
                continue
            if name_filter and len(f) > 3 and not name_filter(f[3]):
                continue
            iv[f[0]].append((int(f[1]), int(f[2])))
    return {c: merge(v) for c, v in iv.items()}


def censat_keep(name):
    # 'ct' = centromeric transition (not satellite array itself)
    return not name.split("(")[0].split("_")[0].lower() == "ct"


def main(a):
    lengths = {}
    with open(a.fai) as fh:
        for line in fh:
            f = line.split("\t")
            lengths[f[0]] = int(f[1])
    # --names given: annotation uses chr1_PATERNAL-style names (official HG002 tracks);
    # no --names: annotation is already in the FASTA's own (accession) coordinates.
    acc2name = read_names(a.names, a.hap) if a.names else {acc: acc for acc in lengths}
    name2acc = {n: acc for acc, n in acc2name.items() if acc in lengths}
    keep = set(name2acc)
    if not keep:
        sys.exit(f"[error] no chromosome names matched between {a.names} and {a.fai}")

    raw = {
        "issues": read_bed(a.issues, keep),
        "satellite": read_bed(a.censat, keep, censat_keep),
        "segdup": read_bed(a.segdup, keep),
        "str": read_bed(a.str, keep),
    }
    hets = read_bed(a.hets, keep)

    os.makedirs(a.outdir, exist_ok=True)
    out = {c: open(os.path.join(a.outdir, f"{c}.bed"), "w") for c in CATEGORIES}
    totals = defaultdict(int)
    for name in sorted(keep):
        acc = name2acc[name]
        taken = []
        for c in CATEGORIES[:-1]:
            mine = subtract(raw[c].get(name, []), taken)
            for s, e in mine:
                out[c].write(f"{acc}\t{s}\t{e}\n")
                totals[c] += e - s
            taken = merge(taken + mine)
        rest = subtract([[0, lengths[acc]]], taken)
        for s, e in rest:
            out["rest"].write(f"{acc}\t{s}\t{e}\n")
            totals["rest"] += e - s
    for fh in out.values():
        fh.close()

    with open(os.path.join(a.outdir, "hets.bed"), "w") as fh:
        n = 0
        for name in sorted(hets):
            for s, e in hets[name]:
                fh.write(f"{name2acc[name]}\t{s}\t{e}\n")
                n += 1
    with open(os.path.join(a.outdir, "summary.tsv"), "w") as fh:
        fh.write("category\tbp\n")
        for c in CATEGORIES:
            fh.write(f"{c}\t{totals[c]}\n")
        fh.write(f"het_sites\t{n}\n")
        fh.write(f"chromosomes\t{len(keep)}\n")
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for opt in ("fai", "censat", "segdup", "str", "hets", "outdir"):
        p.add_argument(f"--{opt}", required=True)
    p.add_argument("--names", default="")
    p.add_argument("--hap", default="")
    p.add_argument("--issues", default="")
    sys.exit(main(p.parse_args()))
