"""Helpers shared by all rules."""


def units_of(trio, role, platform):
    """All unit rows of one data type (hifi | illumina | hic) for one person in one trio."""
    sel = units[(units["trio"] == trio) & (units["role"] == role) & (units["platform"] == platform)]
    if sel.empty:
        raise ValueError(f"No {platform} units for {trio}/{role} in {config['units']}")
    return sel


def raw_reads(trio, role, read, platform):
    """Downloaded FASTQ files of one data type for one person; read is 'R1' or 'R2'."""
    return [f"{RAW}/{trio}/{role}/{u}_{read}.fq.gz" for u in units_of(trio, role, platform)["unit"]]


def unit_url(wildcards):
    row = units.loc[(wildcards.trio, wildcards.role, wildcards.unit)]
    url = row["r1"] if wildcards.read == "R1" else row["r2"]
    if not url or url == "TODO":
        raise ValueError(
            f"Missing URL for {wildcards.trio}/{wildcards.role}/{wildcards.unit} {wildcards.read}; "
            "fill config/units.tsv (see workflow/scripts/fetch_ena_manifest.py)"
        )
    return url


def target_cov(platform):
    return config["target_coverage"][platform]
