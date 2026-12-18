#!/usr/bin/env python3
"""Fill r1/r2 URLs in config/units.tsv from the ENA manifest.

For every row whose `unit` is a run accession (SRR/ERR/DRR) and whose r1 is empty or
TODO, the download URLs are looked up in results/manifest/ena_runs.tsv (written by
fetch_ena_manifest.py). Rows with URLs already filled in (e.g. HG003/HG004 from NIST)
are left alone. Comment lines are kept.

Usage:
    python -I workflow/scripts/fill_units.py config/units.tsv results/manifest/ena_runs.tsv
"""
import csv
import re
import sys
from pathlib import Path

RUN = re.compile(r"^[SED]RR\d+$")


def pick_urls(urls: str, layout: str) -> tuple[str, str]:
    files = [u for u in urls.split(";") if u]
    if layout.upper() == "PAIRED":
        r1 = next((u for u in files if re.search(r"_1\.f(ast)?q\.gz$", u)), "")
        r2 = next((u for u in files if re.search(r"_2\.f(ast)?q\.gz$", u)), "")
        return r1, r2
    single = [u for u in files if not re.search(r"_[12]\.f(ast)?q\.gz$", u)]
    return (single or files or [""])[0], ""


def main(units_path: str, manifest_path: str) -> int:
    with open(manifest_path, newline="") as fh:
        runs = {r["run"]: r for r in csv.DictReader(fh, delimiter="\t")}

    lines = Path(units_path).read_text().splitlines()
    out, header, missing = [], None, []
    for line in lines:
        if line.startswith("#") or not line.strip():
            out.append(line)
            continue
        fields = line.split("\t")
        if header is None:
            header = fields
            out.append(line)
            continue
        row = dict(zip(header, fields + [""] * (len(header) - len(fields))))
        if RUN.match(row["unit"]) and row["r1"] in ("", "TODO"):
            info = runs.get(row["unit"])
            if info is None:
                missing.append(row["unit"])
            else:
                row["r1"], row["r2"] = pick_urls(info["fastq_urls"], info["layout"])
                if not row["r1"]:
                    missing.append(f"{row['unit']} (no FASTQ URL in ENA)")
        out.append("\t".join(row[c] for c in header))

    Path(units_path).write_text("\n".join(out) + "\n")
    for line in out:
        if not line.startswith("#"):
            print(line)
    if missing:
        print(f"\n[warn] not found in manifest: {', '.join(missing)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    sys.exit(main(sys.argv[1], sys.argv[2]))
