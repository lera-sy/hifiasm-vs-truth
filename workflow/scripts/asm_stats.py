#!/usr/bin/env python3
"""Contiguity statistics for assemblies, computed from samtools .fai indexes.

Usage: asm_stats.py GENOME_SIZE OUT.tsv LABEL=path.fai [LABEL=path.fai ...]

GENOME_SIZE is the expected haploid size in bp (e.g. 3.1e9) for NG50/NG90.
Writes one row per assembly: contigs, total length, largest contig,
N50/N90, NG50/NG90 and L50.
"""
import sys


def nx(lengths, total, frac):
    """Length of the contig at which the cumulative sum reaches frac*total, and its rank."""
    target = total * frac
    cum = 0
    for i, length in enumerate(lengths, 1):
        cum += length
        if cum >= target:
            return length, i
    return 0, len(lengths)


def stats(fai_path, genome_size):
    with open(fai_path) as fh:
        lengths = sorted((int(line.split("\t")[1]) for line in fh if line.strip()), reverse=True)
    total = sum(lengths)
    n50, l50 = nx(lengths, total, 0.5)
    n90, _ = nx(lengths, total, 0.9)
    ng50, _ = nx(lengths, genome_size, 0.5)
    ng90, _ = nx(lengths, genome_size, 0.9)
    return {
        "contigs": len(lengths),
        "total_bp": total,
        "largest_bp": lengths[0] if lengths else 0,
        "N50": n50, "L50": l50, "N90": n90,
        "NG50": ng50, "NG90": ng90,
    }


def main(argv):
    if len(argv) < 4:
        print(__doc__)
        return 1
    genome_size = float(argv[1])
    out = argv[2]
    rows = []
    for arg in argv[3:]:
        label, path = arg.split("=", 1)
        rows.append({"assembly": label, **stats(path, genome_size)})
    cols = list(rows[0])
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
