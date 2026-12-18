#!/usr/bin/env python3
"""How well do the derived strata (our own tracks) reproduce the official ones? (HG002)

For each category: bp in official, bp in derived, shared bp, recall (shared/official),
precision (shared/derived), and Jaccard. Both directories hold accession-coordinate BEDs
from make_strata.py; categories are disjoint within each set.
Usage: compare_strata.py OFFICIAL_DIR DERIVED_DIR LABEL OUT.tsv
"""
import os
import sys
from collections import defaultdict

CATS = ["issues", "satellite", "segdup", "str", "rest", "hets"]


def read(path):
    iv = defaultdict(list)
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                f = line.split("\t")
                iv[f[0]].append([int(f[1]), int(f[2])])
    out = {}
    for c, v in iv.items():
        v.sort()
        m = []
        for s, e in v:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def overlap(a, b):
    i = j = t = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s < e:
            t += e - s
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return t


def main(off_dir, der_dir, label, out):
    with open(out, "w") as fh:
        fh.write("label\tcategory\tofficial_bp\tderived_bp\tshared_bp\trecall\tprecision\tjaccard\n")
        for cat in CATS:
            o, d = read(f"{off_dir}/{cat}.bed"), read(f"{der_dir}/{cat}.bed")
            ob = sum(e - s for v in o.values() for s, e in v)
            db = sum(e - s for v in d.values() for s, e in v)
            sh = sum(overlap(o[c], d[c]) for c in o if c in d)
            un = ob + db - sh
            fh.write("\t".join(map(str, [
                label, cat, ob, db, sh,
                f"{sh / ob:.4f}" if ob else "NA",
                f"{sh / db:.4f}" if db else "NA",
                f"{sh / un:.4f}" if un else "NA"])) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:5])
