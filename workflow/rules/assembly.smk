"""Phase 2 — assembly.

1. yak counts k-mers in each parent's short reads (the trio-binning signal).
2. hifiasm runs twice on the same output prefix:
   - HiFi-only (no parental data): the control. Writes the error-corrected reads and
     overlaps to .bin files.
   - trio mode (-1 paternal -2 maternal): reuses those .bin files, so it only redoes
     the graph-phasing step and costs a fraction of the first run.
3. Contig graphs (GFA) are converted to FASTA for the evaluation phases.

hap1 = paternal and hap2 = maternal in trio mode, because the paternal yak db is
passed with -1. In HiFi-only mode hap1/hap2 are arbitrary, which is exactly what the
trio-vs-HiFi-only comparison measures.
"""

ASM = f"{WORK}/{{trio}}/assembly"


rule yak_count:
    input:
        r1=f"{WORK}/{{trio}}/reads/{{role}}.illumina.R1.fq.gz",
        r2=f"{WORK}/{{trio}}/reads/{{role}}.illumina.R2.fq.gz",
    output:
        f"{WORK}/{{trio}}/kmers/{{role}}.yak",
    log:
        "logs/assembly/{trio}_{role}_yak.log",
    conda:
        "../envs/assembly.yaml"
    resources:
        runtime=6 * 60,
        mem_mb=64000,
    threads: 32
    shell:
        # yak docs: pass the reads twice; the first pass fills a Bloom filter that
        # drops singleton (error) k-mers, the second pass counts.
        r"""
        yak count -k31 -b37 -t {threads} -o {output} \
            <(zcat {input.r1} {input.r2}) <(zcat {input.r1} {input.r2}) 2> {log}
        """


rule hifiasm_hifi_only:
    input:
        hifi=f"{WORK}/{{trio}}/reads/child.hifi.fq.gz",
    output:
        hap1=f"{ASM}/asm.bp.hap1.p_ctg.gfa",
        hap2=f"{ASM}/asm.bp.hap2.p_ctg.gfa",
        # Big (tens of GB) and only needed by hifiasm_trio: temp() lets Snakemake delete
        # them once the trio run is done, and accept them being gone afterwards.
        ec=temp(f"{ASM}/asm.ec.bin"),
        ovlp_src=temp(f"{ASM}/asm.ovlp.source.bin"),
        ovlp_rev=temp(f"{ASM}/asm.ovlp.reverse.bin"),
    params:
        prefix=f"{ASM}/asm",
    log:
        "logs/assembly/{trio}_hifiasm_hifi_only.log",
    benchmark:
        "results/benchmarks/{trio}_hifiasm_hifi_only.tsv"
    conda:
        "../envs/assembly.yaml"
    resources:
        runtime=36 * 60,
        mem_mb=128000,   # HG002 30x: peak 82 GB (HiFi-only), 56 GB (trio)
    threads: 64
    shell:
        r"""
        hifiasm --version > {log}
        hifiasm -o {params.prefix} -t {threads} {input.hifi} 2>> {log}
        """


rule hifiasm_trio:
    input:
        hifi=f"{WORK}/{{trio}}/reads/child.hifi.fq.gz",
        pat=f"{WORK}/{{trio}}/kmers/father.yak",
        mat=f"{WORK}/{{trio}}/kmers/mother.yak",
        # Not read directly, but hifiasm picks these up from the shared prefix and skips
        # error correction + overlapping (visible as a much shorter run time in
        # results/benchmarks/). Listing them makes Snakemake run the control first.
        ec=f"{ASM}/asm.ec.bin",
        ovlp_src=f"{ASM}/asm.ovlp.source.bin",
        ovlp_rev=f"{ASM}/asm.ovlp.reverse.bin",
    output:
        hap1=f"{ASM}/asm.dip.hap1.p_ctg.gfa",
        hap2=f"{ASM}/asm.dip.hap2.p_ctg.gfa",
    params:
        prefix=f"{ASM}/asm",
    log:
        "logs/assembly/{trio}_hifiasm_trio.log",
    benchmark:
        "results/benchmarks/{trio}_hifiasm_trio.tsv"
    conda:
        "../envs/assembly.yaml"
    resources:
        runtime=24 * 60,
        mem_mb=128000,   # HG002 30x: peak 82 GB (HiFi-only), 56 GB (trio)
    threads: 64
    shell:
        r"""
        hifiasm --version > {log}
        hifiasm -o {params.prefix} -t {threads} -1 {input.pat} -2 {input.mat} {input.hifi} 2>> {log}
        """


# Hi-C mode runs in its own prefix on Lustre: it cannot reuse the HiFi-only .bin files
# (deleted after the trio run), and its intermediates are large.
HIC_ASM = f"{os.path.dirname(RAW)}/hic_asm"


rule hifiasm_hic:
    """Hi-C phased assembly (hifiasm --h1/--h2): phasing without parental data.
    hap1/hap2 are NOT tied to a parent here: hifiasm phases within each chromosome,
    but which copy is called hap1 is arbitrary per chromosome."""
    input:
        hifi=f"{WORK}/{{trio}}/reads/child.hifi.fq.gz",
        r1=f"{HIC_READS}/{{trio}}/hic.R1.fq.gz",
        r2=f"{HIC_READS}/{{trio}}/hic.R2.fq.gz",
    output:
        hap1=f"{HIC_ASM}/{{trio}}/asm.hic.hap1.p_ctg.gfa",
        hap2=f"{HIC_ASM}/{{trio}}/asm.hic.hap2.p_ctg.gfa",
    params:
        prefix=f"{HIC_ASM}/{{trio}}/asm",
    log:
        "logs/assembly/{trio}_hifiasm_hic.log",
    benchmark:
        "results/benchmarks/{trio}_hifiasm_hic.tsv"
    conda:
        "../envs/assembly.yaml"
    resources:
        runtime=36 * 60,
        mem_mb=200000,
    threads: 64
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {params.prefix})
        hifiasm --version > {log}
        hifiasm -o {params.prefix} -t {threads} --h1 {input.r1} --h2 {input.r2} {input.hifi} 2>> {log}
        # keep only the two haplotype contig graphs; the rest is tens of GB of intermediates
        rm -f {params.prefix}.*.bin {params.prefix}.*utg*.gfa {params.prefix}.hic.p_ctg.gfa \
            || echo "[warn] could not remove all hifiasm intermediates" >> {log}
        """


MODE_INFIX = {"trio": "dip", "hifi_only": "bp", "hic": "hic"}


def mode_gfa(w):
    if w.mode == "hic":
        return f"{HIC_ASM}/{w.trio}/asm.hic.{w.hap}.p_ctg.gfa"
    return f"{WORK}/{w.trio}/assembly/asm.{MODE_INFIX[w.mode]}.{w.hap}.p_ctg.gfa"


rule gfa_to_fasta:
    """Contig sequences from the S-lines of the GFA, bgzipped and indexed.
    Output names: {mode}.{hap}.fa.gz with mode = trio | hifi_only | hic, hap = hap1 | hap2."""
    input:
        mode_gfa,
    output:
        fa=f"{ASM}/{{mode}}.{{hap}}.fa.gz",
        fai=f"{ASM}/{{mode}}.{{hap}}.fa.gz.fai",
    wildcard_constraints:
        mode=MODE_RE,
        hap="hap1|hap2",
    conda:
        "../envs/download.yaml"
    resources:
        runtime=60,
        mem_mb=8000,
    threads: 4
    shell:
        r"""
        awk '$1 == "S" {{ print ">" $2; print $3 }}' {input} | bgzip -@ {threads} > {output.fa}
        samtools faidx {output.fa}
        """
