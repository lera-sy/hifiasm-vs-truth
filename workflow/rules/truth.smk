"""Phase 4 — compare every assembly haplotype with the truth / comparison haplotypes.

Every assembly haplotype (trio and HiFi-only, hap1 and hap2) is aligned to BOTH
reference haplotypes (paternal and maternal) with minimap2 -x asm5. That gives:
  - matched pairs (trio hap1 vs paternal, trio hap2 vs maternal): differences are
    assembly errors (HG002: errors against the Q100 genome);
  - unmatched pairs: real heterozygous differences + errors, which also shows how
    well each haplotype tracks one parent along the chromosome.
paftools.js call turns each alignment into SNV/indel calls; truth_summary.py makes
per-chromosome and genome-wide tables (coverage of the truth, identity, breaks, errors).
Large files (PAF, VCF) stay on GPFS scratch; small tables go to results/truth/.
"""

TRUTH_DIR = f"{WORK}/{{trio}}/truth"
TRUTH_RES = "results/truth"
REF_HAPS = ["paternal", "maternal"]


rule ref_chrom_names:
    """GenBank accession -> chromosome name, from NCBI's sequence report."""
    output:
        f"{WORK}/{{trio}}/reference/{{hap}}.names.tsv",
    wildcard_constraints:
        hap="paternal|maternal",
    params:
        acc=lambda w: config["references"][w.trio][w.hap],
    log:
        "logs/truth/{trio}_{hap}_names.log",
    conda:
        "../envs/download.yaml"
    resources:
        runtime=30,
        mem_mb=2000,
    threads: 1
    shell:
        r"""
        datasets summary genome accession {params.acc} --report sequence --as-json-lines 2> {log} \
          | dataformat tsv genome-seq --fields genbank-seq-acc,chr-name,seq-length > {output} 2>> {log}
        """


rule align_to_truth:
    input:
        asm=lambda w: f"{WORK}/{w.trio}/assembly/{w.mode}.{w.hap}.fa.gz",
        ref=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz",
    output:
        f"{TRUTH_DIR}/{{mode}}.{{hap}}_vs_{{ref}}.paf.gz",
    wildcard_constraints:
        mode=MODE_RE,
        hap="hap1|hap2",
        ref="paternal|maternal",
    log:
        "logs/truth/{trio}_{mode}_{hap}_vs_{ref}_minimap2.log",
    benchmark:
        "results/benchmarks/{trio}_{mode}_{hap}_vs_{ref}_minimap2.tsv"
    conda:
        "../envs/truth.yaml"
    resources:
        runtime=8 * 60,
        mem_mb=64000,
    threads: 32
    shell:
        # asm5: assembly-to-reference for <~1% divergence; --cs/--eqx for exact differences
        r"""
        set -euo pipefail
        minimap2 -t {threads} -cx asm5 --cs --eqx {input.ref} {input.asm} 2> {log} \
          | bgzip -@ 4 > {output}
        """


rule call_vs_truth:
    """SNVs and indels between assembly and truth (paftools.js call, 10 kb min alignment)."""
    input:
        paf=f"{TRUTH_DIR}/{{mode}}.{{hap}}_vs_{{ref}}.paf.gz",
        ref=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz",
    output:
        f"{TRUTH_DIR}/{{mode}}.{{hap}}_vs_{{ref}}.calls.vcf.gz",
    wildcard_constraints:
        mode=MODE_RE,
        hap="hap1|hap2",
        ref="paternal|maternal",
    params:
        tmp=lambda w: f"{WORK}/{w.trio}/truth/tmp_{w.mode}_{w.hap}_{w.ref}",
    log:
        "logs/truth/{trio}_{mode}_{hap}_vs_{ref}_call.log",
    conda:
        "../envs/truth.yaml"
    resources:
        runtime=4 * 60,
        mem_mb=32000,
    threads: 4
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.tmp}
        zcat {input.ref} > {params.tmp}/ref.fa
        zcat {input.paf} | sort -k6,6 -k8,8n -S 8G -T {params.tmp} > {params.tmp}/sorted.paf
        paftools.js call -l 10000 -L 10000 -f {params.tmp}/ref.fa {params.tmp}/sorted.paf 2> {log} \
          | bgzip > {output}
        rm -rf {params.tmp}
        """


rule truth_summary:
    input:
        paf=f"{TRUTH_DIR}/{{mode}}.{{hap}}_vs_{{ref}}.paf.gz",
        vcf=f"{TRUTH_DIR}/{{mode}}.{{hap}}_vs_{{ref}}.calls.vcf.gz",
        names=f"{WORK}/{{trio}}/reference/{{ref}}.names.tsv",
    output:
        chrom=f"{TRUTH_RES}/{{trio}}/{{mode}}.{{hap}}_vs_{{ref}}.per_chrom.tsv",
        total=f"{TRUTH_RES}/{{trio}}/{{mode}}.{{hap}}_vs_{{ref}}.total.tsv",
    wildcard_constraints:
        mode=MODE_RE,
        hap="hap1|hap2",
        ref="paternal|maternal",
    params:
        label="{trio}:{mode}.{hap}_vs_{ref}",
    resources:
        runtime=60,
        mem_mb=8000,
    threads: 1
    shell:
        "python -I workflow/scripts/truth_summary.py {input.paf} {input.vcf} {input.names} "
        "{params.label} {output.chrom} {output.total}"


rule truth_table:
    """One genome-wide table per trio with all 8 comparisons."""
    input:
        lambda w: [f"{TRUTH_RES}/{w.trio}/{m}.{h}_vs_{r}.total.tsv"
                   for m in MODES for h in HAPS for r in REF_HAPS],
    output:
        f"{TRUTH_RES}/{{trio}}/truth_comparison.tsv",
    shell:
        "head -1 {input[0]} > {output} && for f in {input}; do tail -n +2 $f; done >> {output}"


localrules: truth_table
