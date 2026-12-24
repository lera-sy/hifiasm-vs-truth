"""Phase 3 — standard (reference-free) evaluation of every assembly.

For each trio x mode (trio | hifi_only | hic) x haplotype (hap1 | hap2):
  - contiguity: N50/NG50 etc. from the .fai index (own script, one table per trio)
  - phasing: yak trioeval switch / hamming error rates against the parental k-mers
  - Merqury: consensus QV, k-mer completeness and the hap-mer blob plot
  - compleasm: gene completeness with the primates BUSCO lineage

Large intermediate k-mer databases live on Lustre scratch (next to raw/); only small
summary files go to results/eval/ (these are the files that end up on GitHub).
"""
import os

LUSTRE_HVT = os.path.dirname(RAW)            # $VSC_SCRATCH_LUSTRE1/hvt
KMERDB = f"{LUSTRE_HVT}/kmerdb"
COMPLEASM_LIB = f"{LUSTRE_HVT}/compleasm_lib"
EVAL = "results/eval"
HAPS = ["hap1", "hap2"]
MERYL_K = 21                                 # Merqury's best_k for a ~3.1 Gb genome
COMPLEASM_LINEAGE = "primates"


def genome_size_bp():
    g = str(config["genome_size"]).lower()
    mult = {"k": 1e3, "m": 1e6, "g": 1e9}.get(g[-1], 1)
    return float(g.rstrip("kmg")) * mult


def asm(trio, mode, hap):
    return f"{WORK}/{trio}/assembly/{mode}.{hap}.fa.gz"


localrules: contiguity


# ---------------------------------------------------------------- contiguity
rule contiguity:
    input:
        lambda w: [asm(w.trio, m, h) + ".fai" for m in MODES for h in HAPS],
    output:
        f"{EVAL}/{{trio}}/contiguity.tsv",
    params:
        gsize=genome_size_bp(),
        pairs=lambda w: " ".join(f"{m}.{h}={asm(w.trio, m, h)}.fai" for m in MODES for h in HAPS),
    shell:
        "python -I workflow/scripts/asm_stats.py {params.gsize} {output} {params.pairs}"


# ---------------------------------------------------------------- phasing
rule yak_trioeval:
    input:
        pat=f"{WORK}/{{trio}}/kmers/father.yak",
        mat=f"{WORK}/{{trio}}/kmers/mother.yak",
        fa=lambda w: asm(w.trio, w.mode, w.hap),
    output:
        f"{EVAL}/{{trio}}/{{mode}}.{{hap}}.trioeval.txt",
    wildcard_constraints:
        mode=MODE_RE,
        hap="hap1|hap2",
    log:
        "logs/eval/{trio}_{mode}_{hap}_trioeval.log",
    conda:
        "../envs/assembly.yaml"
    resources:
        runtime=4 * 60,
        mem_mb=64000,
    threads: 16
    shell:
        # The W line = switch errors, H line = hamming errors (see yak docs).
        # Only the summary lines are kept (W = switch, H = hamming, N = k-mer level); the
        # per-contig lines are megabytes and are not used downstream.
        "yak trioeval -t {threads} {input.pat} {input.mat} {input.fa} 2> {log} "
        "| grep -E '^(C[[:space:]]+[WHN]|W|H|N)[[:space:]]' > {output}"


# ---------------------------------------------------------------- k-mer dbs
def meryl_reads(w):
    if w.role == "child":
        return [f"{WORK}/{w.trio}/reads/child.hifi.fq.gz"]
    return [f"{WORK}/{w.trio}/reads/{w.role}.illumina.{r}.fq.gz" for r in ("R1", "R2")]


rule meryl_count:
    """k-mer database per person: child from its HiFi reads, parents from their Illumina reads."""
    input:
        meryl_reads,
    output:
        # temp(): deleted automatically once Merqury has used them (each is tens of GB)
        temp(directory(f"{KMERDB}/{{trio}}/{{role}}.meryl")),
    params:
        k=MERYL_K,
        mem_gb=lambda w, resources: int(resources.mem_mb / 1000 * 0.8),
    log:
        "logs/eval/{trio}_{role}_meryl.log",
    conda:
        "../envs/merqury.yaml"
    resources:
        runtime=12 * 60,
        mem_mb=120000,
    threads: 32
    shell:
        "meryl count k={params.k} threads={threads} memory={params.mem_gb} output {output} {input} 2> {log}"


rule hapmers:
    """Parent-specific k-mers that are also seen in the child (Merqury trio mode)."""
    input:
        mat=f"{KMERDB}/{{trio}}/mother.meryl",
        pat=f"{KMERDB}/{{trio}}/father.meryl",
        child=f"{KMERDB}/{{trio}}/child.meryl",
    output:
        mat=temp(directory(f"{KMERDB}/{{trio}}/hapmers/mat.hapmer.meryl")),
        pat=temp(directory(f"{KMERDB}/{{trio}}/hapmers/pat.hapmer.meryl")),
    params:
        wd=f"{KMERDB}/{{trio}}/hapmers",
    log:
        os.path.abspath("logs/eval/{trio}_hapmers.log"),
    conda:
        "../envs/merqury.yaml"
    resources:
        runtime=6 * 60,
        mem_mb=64000,
    threads: 16
    shell:
        # Short link names (mat/pat) make hapmers.sh name its outputs mat.*/pat.*.
        r"""
        set -euo pipefail
        export MERQURY="${{MERQURY:-$(dirname "$(readlink -f "$(command -v merqury.sh)")")}}"
        rm -rf {params.wd} && mkdir -p {params.wd} && cd {params.wd}
        ln -sfn {input.mat} mat.meryl; ln -sfn {input.pat} pat.meryl; ln -sfn {input.child} child.meryl
        # hapmers.sh can end with a non-zero exit code even after printing "Done!" and
        # writing both databases (e.g. from its optional plotting/module steps). Judge
        # success by the databases themselves instead of by the script's exit code.
        rc=0
        OMP_NUM_THREADS={threads} "$MERQURY/trio/hapmers.sh" mat.meryl pat.meryl child.meryl > {log} 2>&1 || rc=$?
        [ "$rc" -eq 0 ] || echo "[warn] hapmers.sh exited with code $rc; checking its outputs" >> {log}
        for h in mat pat; do
          # hapmers.sh makes {{mat,pat}}.hapmer.meryl a SYMLINK to e.g. mat.inherited.gt3.meryl.
          # Replace the link by the real database, so the cleanup below cannot delete its target.
          if [ -L $h.hapmer.meryl ]; then
            target=$(readlink -f $h.hapmer.meryl)
            rm $h.hapmer.meryl && mv "$target" $h.hapmer.meryl
          fi
          [ -d $h.hapmer.meryl ] && [ -n "$(ls -A $h.hapmer.meryl)" ] \
            || {{ echo "[error] $h.hapmer.meryl is missing or empty" >&2; exit 1; }}
        done
        # hapmers.sh leaves large intermediate databases (tens of GB); Merqury only needs
        # the two *.hapmer.meryl databases, so drop everything else (links excepted).
        # Cleanup must never fail the job: on the parallel file systems rm can report
        # errors (e.g. files still being released) even though the results are fine.
        find . -maxdepth 1 -name "*.meryl" ! -name "*.hapmer.meryl" ! -type l -exec rm -rf {{}} + \
            || echo "[warn] could not remove all intermediate databases" >&2
        """


# ---------------------------------------------------------------- Merqury
rule merqury:
    """QV, completeness and hap-mer blob plot for one assembly mode (both haplotypes).
    Runs in a Lustre work dir; the small result files are copied to results/eval/."""
    input:
        child=f"{KMERDB}/{{trio}}/child.meryl",
        mat=f"{KMERDB}/{{trio}}/hapmers/mat.hapmer.meryl",
        pat=f"{KMERDB}/{{trio}}/hapmers/pat.hapmer.meryl",
        hap1=lambda w: asm(w.trio, w.mode, "hap1"),
        hap2=lambda w: asm(w.trio, w.mode, "hap2"),
    output:
        qv=f"{EVAL}/{{trio}}/merqury_{{mode}}/{{mode}}.qv",
        comp=f"{EVAL}/{{trio}}/merqury_{{mode}}/{{mode}}.completeness.stats",
    wildcard_constraints:
        mode=MODE_RE,
    params:
        wd=f"{KMERDB}/{{trio}}/merqury_{{mode}}",
        outdir=lambda w: os.path.abspath(f"{EVAL}/{w.trio}/merqury_{w.mode}"),
    log:
        os.path.abspath("logs/eval/{trio}_{mode}_merqury.log"),
    conda:
        "../envs/merqury.yaml"
    resources:
        runtime=12 * 60,
        mem_mb=200000,   # 128 GB was not enough for KSA001 trio mode (parallel meryl sub-steps)
    threads: 32
    shell:
        r"""
        set -euo pipefail
        # merqury.sh refuses to run unless $MERQURY points at its install directory
        export MERQURY="${{MERQURY:-$(dirname "$(readlink -f "$(command -v merqury.sh)")")}}"
        rm -rf {params.wd} && mkdir -p {params.wd} {params.outdir}
        zcat {input.hap1} > {params.wd}/hap1.fasta
        zcat {input.hap2} > {params.wd}/hap2.fasta
        cd {params.wd}
        OMP_NUM_THREADS={threads} merqury.sh {input.child} {input.mat} {input.pat} \
            hap1.fasta hap2.fasta {wildcards.mode} > {log} 2>&1
        # merqury.sh can exit 0 after an internal failure (e.g. a full disk), leaving
        # half-written tables. Fail loudly unless both haplotypes and "Both" have a QV,
        # and completeness has an "all" row for each haplotype.
        # Merqury writes the detail of each sub-step to logs/ in its work dir; keep a copy
        mkdir -p {params.outdir}/merqury_logs && cp logs/*.log {params.outdir}/merqury_logs/ 2>/dev/null || true
        for h in hap1 hap2 Both; do
          awk -v h=$h '$1 == h && NF >= 4 {{ok=1}} END {{exit !ok}}' {wildcards.mode}.qv \
            || {{ echo "[error] no QV line for $h in {wildcards.mode}.qv" >&2; exit 1; }}
        done
        for h in hap1 hap2; do
          awk -v h=$h '$1 == h && $2 == "all" {{ok=1}} END {{exit !ok}}' {wildcards.mode}.completeness.stats \
            || {{ echo "[error] no completeness row for $h" >&2; exit 1; }}
        done
        # keep the small, readable outputs (tables + plots); drop the big intermediates
        cp {wildcards.mode}.qv {wildcards.mode}.completeness.stats {params.outdir}/
        cp {wildcards.mode}*.png {wildcards.mode}*.stats {wildcards.mode}*.hapmers.count {params.outdir}/ 2>/dev/null || true
        cd / && rm -rf {params.wd} || echo "[warn] could not fully remove {params.wd}" >&2
        """


# ---------------------------------------------------------------- compleasm
rule compleasm_lineage:
    output:
        f"{COMPLEASM_LIB}/{COMPLEASM_LINEAGE}.done",
    params:
        lib=COMPLEASM_LIB,
        lineage=COMPLEASM_LINEAGE,
    log:
        "logs/eval/compleasm_download.log",
    conda:
        "../envs/compleasm.yaml"
    resources:
        runtime=60,
        mem_mb=4000,
    threads: 1
    shell:
        "compleasm download {params.lineage} -L {params.lib} > {log} 2>&1 && touch {output}"


rule compleasm:
    input:
        lib=rules.compleasm_lineage.output,
        fa=lambda w: asm(w.trio, w.mode, w.hap),
    output:
        f"{EVAL}/{{trio}}/compleasm/{{mode}}.{{hap}}.summary.txt",
    wildcard_constraints:
        mode=MODE_RE,
        hap="hap1|hap2",
    params:
        lib=COMPLEASM_LIB,
        lineage=COMPLEASM_LINEAGE,
        wd=f"{KMERDB}/{{trio}}/compleasm/{{mode}}.{{hap}}",
    log:
        "logs/eval/{trio}_{mode}_{hap}_compleasm.log",
    conda:
        "../envs/compleasm.yaml"
    resources:
        runtime=8 * 60,
        mem_mb=48000,
    threads: 16
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.wd} && mkdir -p {params.wd}
        zcat {input.fa} > {params.wd}/asm.fasta
        compleasm run -a {params.wd}/asm.fasta -o {params.wd}/out -l {params.lineage} \
            -L {params.lib} -t {threads} > {log} 2>&1
        cp {params.wd}/out/summary.txt {output}
        rm -rf {params.wd} || echo "[warn] could not fully remove {params.wd}" >&2
        """


rule yak_trioeval_reference:
    """Phasing of the truth/reference haplotypes themselves, scored with the parents'
    k-mers exactly like our assemblies (switch and hamming error). Not fully independent:
    the KSA001 reference was itself built with the same parental data."""
    input:
        pat=f"{WORK}/{{trio}}/kmers/father.yak",
        mat=f"{WORK}/{{trio}}/kmers/mother.yak",
        fa=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz",
    output:
        f"{EVAL}/{{trio}}/reference.{{ref}}.trioeval.txt",
    wildcard_constraints:
        ref="paternal|maternal",
    log:
        "logs/eval/{trio}_reference_{ref}_trioeval.log",
    conda:
        "../envs/assembly.yaml"
    resources:
        runtime=4 * 60,
        mem_mb=64000,
    threads: 16
    shell:
        # Only the summary lines are kept (W = switch, H = hamming, N = k-mer level); the
        # per-contig lines are megabytes and are not used downstream.
        "yak trioeval -t {threads} {input.pat} {input.mat} {input.fa} 2> {log} "
        "| grep -E '^(C[[:space:]]+[WHN]|W|H|N)[[:space:]]' > {output}"
