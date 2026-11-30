"""Merge each person's runs and downsample to the shared target coverage (rasusa).
If a sample already has less than the target, rasusa keeps all reads and the QC
table makes that visible."""


rule downsample_hifi:
    input:
        lambda w: raw_reads(w.trio, "child", "R1"),
    output:
        f"{WORK}/{{trio}}/reads/child.hifi.fq.gz",
    params:
        cov=target_cov("hifi"),
        gsize=config["genome_size"],
        seed=config["downsample_seed"],
        tmp=lambda w: f"{WORK}/{w.trio}/tmp/child_hifi",
    log:
        "logs/downsample/{trio}_child_hifi.log",
    conda:
        "../envs/reads.yaml"
    resources:
        runtime=12 * 60,
        mem_mb=16000,
    threads: 4
    shell:
        # rasusa reads its input twice (lengths first, then sampling), so it needs a real file, not a pipe.
        r"""
        set -euo pipefail
        mkdir -p {params.tmp}
        cat {input} > {params.tmp}/hifi.fq.gz
        rasusa reads --coverage {params.cov} --genome-size {params.gsize} \
            --seed {params.seed} -O g -o {output} {params.tmp}/hifi.fq.gz 2> {log}
        rm -rf {params.tmp}
        """


rule downsample_illumina:
    input:
        r1=lambda w: raw_reads(w.trio, w.role, "R1"),
        r2=lambda w: raw_reads(w.trio, w.role, "R2"),
    output:
        r1=f"{WORK}/{{trio}}/reads/{{role}}.illumina.R1.fq.gz",
        r2=f"{WORK}/{{trio}}/reads/{{role}}.illumina.R2.fq.gz",
    params:
        cov=target_cov("illumina"),
        gsize=config["genome_size"],
        seed=config["downsample_seed"],
        tmp=lambda w: f"{WORK}/{w.trio}/tmp/{w.role}",
    log:
        "logs/downsample/{trio}_{role}_illumina.log",
    conda:
        "../envs/reads.yaml"
    resources:
        runtime=12 * 60,
        mem_mb=16000,
    threads: 4
    shell:
        # Concatenated gzip files are valid gzip, so multiple runs merge with plain cat.
        r"""
        set -euo pipefail
        mkdir -p {params.tmp}
        cat {input.r1} > {params.tmp}/R1.fq.gz
        cat {input.r2} > {params.tmp}/R2.fq.gz
        rasusa reads --coverage {params.cov} --genome-size {params.gsize} --seed {params.seed} \
            -O g -o {output.r1} -o {output.r2} {params.tmp}/R1.fq.gz {params.tmp}/R2.fq.gz 2> {log}
        rm -rf {params.tmp}
        """


rule read_stats:
    """Read count, N50 and coverage before assembly — goes straight into the README."""
    input:
        hifi=f"{WORK}/{{trio}}/reads/child.hifi.fq.gz",
        illumina=expand(f"{WORK}/{{{{trio}}}}/reads/{{role}}.illumina.{{read}}.fq.gz",
                        role=["father", "mother"], read=["R1", "R2"]),
    output:
        "results/qc/{trio}.read_stats.tsv",
    log:
        "logs/qc/{trio}_read_stats.log",
    conda:
        "../envs/reads.yaml"
    resources:
        runtime=6 * 60,
        mem_mb=8000,
    threads: 8
    shell:
        "seqkit stats -a -T -j {threads} {input.hifi} {input.illumina} > {output} 2> {log}"
