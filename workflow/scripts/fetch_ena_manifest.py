#!/usr/bin/env python3
"""List every sequencing run in the project's BioProjects (via the ENA portal API)
so you can decide which runs go into config/units.tsv.

Usage (on a VSC login node, which has internet access):
    python -I workflow/scripts/fetch_ena_manifest.py config/config.yaml [extra run accessions...]

Writes results/manifest/ena_runs.tsv and prints a short summary per run:
sample, platform, instrument, layout, gigabases, estimated coverage, download URLs.
Uses only the Python standard library (plus PyYAML if available; falls back to a tiny parser).
"""
from __future__ import annotations

import csv
import io
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ENA_API = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = [
    "run_accession", "study_accession", "sample_accession", "sample_alias", "sample_title",
    "instrument_platform", "instrument_model", "library_strategy", "library_layout",
    "read_count", "base_count", "fastq_ftp", "fastq_bytes", "submitted_ftp",
]
HUMAN_GENOME_BP = 3.1e9


def load_bioprojects(config_path: str) -> dict[str, str]:
    text = Path(config_path).read_text()
    try:
        import yaml  # type: ignore
        return yaml.safe_load(text)["bioprojects"]
    except ImportError:
        # minimal fallback: read the "bioprojects:" block
        out, inside = {}, False
        for line in text.splitlines():
            if line.startswith("bioprojects:"):
                inside = True
                continue
            if inside:
                if line and not line.startswith(" "):
                    break
                if ":" in line:
                    key, val = line.split("#")[0].split(":", 1)
                    if val.strip():
                        out[key.strip()] = val.strip()
        return out


def query_ena(accession: str) -> list[dict[str, str]]:
    params = urllib.parse.urlencode({
        "accession": accession,
        "result": "read_run",
        "fields": ",".join(FIELDS),
        "format": "tsv",
        "download": "false",
    })
    with urllib.request.urlopen(f"{ENA_API}?{params}", timeout=120) as resp:
        body = resp.read().decode()
    return parse_tsv(body)


def parse_tsv(body: str) -> list[dict[str, str]]:
    if not body.strip():
        return []
    return list(csv.DictReader(io.StringIO(body), delimiter="\t"))


def to_https(ftp_field: str) -> list[str]:
    """ENA gives 'ftp.sra.ebi.ac.uk/vol1/...;...' without scheme; HTTPS works on the same paths."""
    return [f"https://{p}" for p in ftp_field.split(";") if p]


def summarise(rows: list[dict[str, str]], label: str) -> list[dict[str, str]]:
    out = []
    for r in rows:
        bases = int(r.get("base_count") or 0)
        out.append({
            "trio": label,
            "run": r["run_accession"],
            "sample": r.get("sample_alias") or r.get("sample_title", ""),
            "platform": r.get("instrument_platform", ""),
            "model": r.get("instrument_model", ""),
            "strategy": r.get("library_strategy", ""),
            "layout": r.get("library_layout", ""),
            "gbases": f"{bases / 1e9:.1f}",
            "est_cov": f"{bases / HUMAN_GENOME_BP:.1f}",
            "fastq_urls": ";".join(to_https(r.get("fastq_ftp", ""))),
            "submitted_urls": ";".join(to_https(r.get("submitted_ftp", ""))),
        })
    return out


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print(__doc__)
        return 1
    queries = dict(load_bioprojects(argv[1]))
    for acc in argv[2:]:
        queries[acc] = acc
    table: list[dict[str, str]] = []
    for label, acc in queries.items():
        try:
            rows = query_ena(acc)
        except Exception as exc:  # network errors: report and keep going
            print(f"[warn] {label} ({acc}): {exc}", file=sys.stderr)
            continue
        print(f"[info] {label} ({acc}): {len(rows)} runs", file=sys.stderr)
        table.extend(summarise(rows, label))

    if not table:
        print("[error] nothing retrieved", file=sys.stderr)
        return 2
    out = Path("results/manifest/ena_runs.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(table[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(table)

    show = ["trio", "run", "sample", "platform", "model", "strategy", "layout", "gbases", "est_cov"]
    widths = {c: max(len(c), *(len(r[c]) for r in table)) for c in show}
    print("  ".join(c.ljust(widths[c]) for c in show))
    for r in table:
        print("  ".join(r[c].ljust(widths[c]) for c in show))
    print(f"\nFull table with URLs: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
