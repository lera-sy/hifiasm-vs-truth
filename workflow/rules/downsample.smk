"""Merge each person's runs and downsample to the shared target coverage (rasusa).
If a sample already has less than the target, rasusa keeps all reads and the QC
table makes that visible."""


rule downsample_hifi:
    input:
        lambda w: raw_reads(w.trio, "child", "R1", "hifi"),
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
        # One run: read it in place. Several runs: merge first (rasusa needs a single file per mate).
        mkdir -p {params.tmp}
        files=({input})
        if [ ${{#files[@]}} -eq 1 ]; then in="${{files[0]}}"; else cat {input} > {params.tmp}/hifi.fq.gz; in={params.tmp}/hifi.fq.gz; fi
        rasusa reads --coverage {params.cov} --genome-size {params.gsize} \
            --seed {params.seed} -o {output} "$in" 2> {log}
        rm -rf {params.tmp}
        """


rule downsample_illumina:
    input:
        r1=lambda w: raw_reads(w.trio, w.role, "R1", "illumina"),
        r2=lambda w: raw_reads(w.trio, w.role, "R2", "illumina"),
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
        # One run per mate: read in place. Several: concatenated gzip is valid gzip, so plain cat merges them.
        r"""
        set -euo pipefail
        mkdir -p {params.tmp}
        r1=({input.r1}); r2=({input.r2})
        if [ ${{#r1[@]}} -eq 1 ]; then in1="${{r1[0]}}"; in2="${{r2[0]}}"
        else cat {input.r1} > {params.tmp}/R1.fq.gz; cat {input.r2} > {params.tmp}/R2.fq.gz
             in1={params.tmp}/R1.fq.gz; in2={params.tmp}/R2.fq.gz; fi
        rasusa reads --coverage {params.cov} --genome-size {params.gsize} --seed {params.seed} \
            -o {output.r1} -o {output.r2} "$in1" "$in2" 2> {log}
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


# ---------------------------------------------------------------- Hi-C (third assembly mode)
# Hi-C reads are large and only needed by hifiasm's Hi-C mode, so they live on Lustre
# (next to raw/) and are temp(): deleted once both Hi-C assemblies are done.
HIC_READS = f"{os.path.dirname(RAW)}/hic_reads"


rule downsample_hic:
    input:
        r1=lambda w: raw_reads(w.trio, "child", "R1", "hic"),
        r2=lambda w: raw_reads(w.trio, "child", "R2", "hic"),
    output:
        r1=temp(f"{HIC_READS}/{{trio}}/hic.R1.fq.gz"),
        r2=temp(f"{HIC_READS}/{{trio}}/hic.R2.fq.gz"),
    params:
        cov=target_cov("hic"),
        gsize=config["genome_size"],
        seed=config["downsample_seed"],
        tmp=lambda w: f"{HIC_READS}/{w.trio}/tmp",
    log:
        "logs/downsample/{trio}_child_hic.log",
    conda:
        "../envs/reads.yaml"
    resources:
        runtime=12 * 60,
        mem_mb=16000,
    threads: 4
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.tmp}
        r1=({input.r1}); r2=({input.r2})
        if [ ${{#r1[@]}} -eq 1 ]; then in1="${{r1[0]}}"; in2="${{r2[0]}}"
        else cat {input.r1} > {params.tmp}/R1.fq.gz; cat {input.r2} > {params.tmp}/R2.fq.gz
             in1={params.tmp}/R1.fq.gz; in2={params.tmp}/R2.fq.gz; fi
        rasusa reads --coverage {params.cov} --genome-size {params.gsize} --seed {params.seed} \
            -o {output.r1} -o {output.r2} "$in1" "$in2" 2> {log}
        rm -rf {params.tmp}
        """
