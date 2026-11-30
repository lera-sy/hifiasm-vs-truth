"""Truth / comparison haplotypes from NCBI (HG002 Q100 v1.1 and KSA001).
Both trios are fetched the same way, by GenBank accession, one FASTA per haplotype."""


rule fetch_reference_haplotype:
    output:
        fa=f"{WORK}/{{trio}}/reference/{{hap}}.fa.gz",
        fai=f"{WORK}/{{trio}}/reference/{{hap}}.fa.gz.fai",
    params:
        acc=lambda w: config["references"][w.trio][w.hap],
        tmp=lambda w: f"{WORK}/{w.trio}/reference/tmp_{w.hap}",
    log:
        "logs/reference/{trio}_{hap}.log",
    conda:
        "../envs/download.yaml"
    resources:
        runtime=4 * 60,
        mem_mb=8000,
    threads: 4
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        datasets download genome accession {params.acc} --include genome \
            --filename {params.tmp}/pkg.zip 2> {log}
        unzip -q {params.tmp}/pkg.zip -d {params.tmp}
        cat {params.tmp}/ncbi_dataset/data/{params.acc}/*.fna | bgzip -@ {threads} > {output.fa}
        samtools faidx {output.fa}
        rm -rf {params.tmp}
        """
