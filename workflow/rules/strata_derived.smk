"""Phase 5b — strata from our own annotation (needed for KSA001, which has no published
centromere / segmental-duplication / heterozygous-site tracks).

Per truth haplotype:
  - hets:        align the OTHER truth haplotype to this one, paftools.js call
  - satellites:  Tandem Repeats Finder per sequence (period <= 2000), large arrays
  - segdup:      31-mers occurring >1x in this haplotype (meryl), merged into regions
  - str:         homopolymers >= 10 bp
  - issues:      N runs, and truth 21-mers absent from the child's own HiFi reads
Run on HG002 too: compare_strata.py checks the derived tracks against the official
ones, and the HG002 results with derived tracks should match those with official tracks.
"""

DERIVED = f"{WORK}/{{trio}}/derived"
SD_RES = "results/strata_derived"


def other_ref(w):
    return "maternal" if w.ref == "paternal" else "paternal"


rule align_truth_pair:
    """The other truth haplotype aligned onto this one: differences = heterozygous sites."""
    input:
        target=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz",
        query=lambda w: f"{WORK}/{w.trio}/reference/{other_ref(w)}.fa.gz",
    output:
        paf=temp(f"{DERIVED}/{{ref}}.pair.paf.gz"),
        vcf=f"{DERIVED}/{{ref}}.hets.vcf.gz",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        tmp=lambda w: f"{WORK}/{w.trio}/derived/tmp_pair_{w.ref}",
    log:
        "logs/strata_derived/{trio}_{ref}_pair.log",
    conda:
        "../envs/truth.yaml"
    resources:
        runtime=10 * 60,
        mem_mb=80000,
    threads: 32
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        minimap2 -t {threads} -cx asm5 --cs --eqx {input.target} {input.query} 2> {log} \
          | bgzip -@ 4 > {output.paf}
        zcat {input.target} > {params.tmp}/ref.fa
        zcat {output.paf} | sort -k6,6 -k8,8n -S 16G -T {params.tmp} > {params.tmp}/sorted.paf
        paftools.js call -l 10000 -L 10000 -f {params.tmp}/ref.fa {params.tmp}/sorted.paf 2>> {log} \
          | bgzip > {output.vcf}
        rm -rf {params.tmp}
        """


rule trf_truth:
    """Tandem Repeats Finder on overlapping 2 Mb chunks of every sequence, in parallel.
    Chunking bounds the run time on giant satellite arrays (whole-chromosome TRF on
    HG002 paternal chr1 did not finish in 24 h). A chunk on which TRF still exceeds
    --chunk-timeout is recorded as one whole-chunk tandem repeat (period 0) and logged:
    in practice that only happens inside multi-Mb satellite arrays."""
    input:
        fa=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz",
        fai=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz.fai",
    output:
        f"{DERIVED}/{{ref}}.trf.ngs.gz",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        tmp=lambda w: f"{WORK}/{w.trio}/derived/tmp_trf_{w.ref}",
        chunk=2000000,
        overlap=50000,
        timeout="4h",
    log:
        "logs/strata_derived/{trio}_{ref}_trf.log",
    conda:
        "../envs/derive.yaml"
    resources:
        runtime=24 * 60,
        mem_mb=96000,
    threads: 32
    shell:
        r"""
        set -euo pipefail
        # absolute paths: the work happens inside the temp folder
        fa=$(readlink -f {input.fa})
        out=$(readlink -f {output})
        mkdir -p $(dirname {log}) && : > {log} && log=$(readlink -f {log})
        rm -rf {params.tmp} && mkdir -p {params.tmp} && cd {params.tmp}
        export fa log
        # chunks as samtools regions (1-based, inclusive), overlapping by {params.overlap} bp
        awk -v W={params.chunk} -v O={params.overlap} '{{for(s=1;s<=$2;s+=W){{e=s+W+O-1; if(e>$2)e=$2; print $1":"s"-"e}}}}' \
            {input.fai} > chunks.txt
        echo "[info] $(wc -l < chunks.txt) chunks" >> "$log"
        xargs -P {threads} -I{{}} bash -c 'samtools faidx "$fa" "{{}}" > "{{}}.fa"
            rc=0; timeout {params.timeout} trf "{{}}.fa" 2 7 7 80 10 50 2000 -l 6 -h -ngs > "{{}}.ngs" 2> "{{}}.err" || rc=$?
            if [ "$rc" -eq 124 ]; then
              n=$(grep -v "^>" "{{}}.fa" | tr -d "\n" | wc -c)
              printf "@x\n1 %s 0 0 0 0 0 0\n" "$n" > "{{}}.ngs"
              echo "[warn] TRF timed out on {{}}: whole chunk recorded as tandem repeat" >> "$log"
            fi
            rm -f "{{}}.fa" && touch "{{}}.done"' < chunks.txt 2>> "$log" || true
        n=$(wc -l < chunks.txt); d=$(find . -maxdepth 1 -name "*.done" | wc -l)
        echo "[info] TRF finished $d of $n chunks" >> "$log"
        [ "$n" -eq "$d" ] || {{ tail -n 3 *.err >> "$log" 2>/dev/null || true; exit 1; }}
        # back to whole-sequence coordinates: '@sequence' header, start/end shifted by the chunk start
        while read r; do
          awk -v r="$r" 'BEGIN{{i=index(r,":"); seq=substr(r,1,i-1); split(substr(r,i+1),p,"-"); off=p[1]-1; print "@"seq}}
                         !/^@/ && NF>=2 {{$1+=off; $2+=off; print}}' "$r.ngs"
        done < chunks.txt | gzip > "$out"
        cd .. && rm -rf {params.tmp}
        """


rule dup_kmers:
    """Regions made of 31-mers that occur more than once in this haplotype."""
    input:
        fa=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz",
    output:
        f"{DERIVED}/{{ref}}.dups.bed.gz",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        tmp=lambda w: f"{WORK}/{w.trio}/derived/tmp_dups_{w.ref}",
        mem_gb=lambda w, resources: int(resources.mem_mb / 1000 * 0.8),
    log:
        "logs/strata_derived/{trio}_{ref}_dups.log",
    conda:
        "../envs/merqury.yaml"
    resources:
        runtime=8 * 60,
        mem_mb=96000,
    threads: 16
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        meryl count k=31 threads={threads} memory={params.mem_gb} output {params.tmp}/all.meryl {input.fa} 2> {log}
        meryl greater-than 1 output {params.tmp}/dup.meryl {params.tmp}/all.meryl 2>> {log}
        meryl-lookup -bed -sequence {input.fa} -mers {params.tmp}/dup.meryl 2>> {log} \
          | awk -F'\t' 'NF>=3 && $2 ~ /^[0-9]+$/ {{print $1"\t"$2"\t"$3}}' \
          | sort -k1,1 -k2,2n -S 16G -T {params.tmp} \
          | awk -F'\t' 'BEGIN{{OFS="\t"}} $1!=c || $2>e {{if(c!="")print c,s,e; c=$1;s=$2;e=$3; next}} $3>e{{e=$3}} END{{if(c!="")print c,s,e}}' \
          | gzip > {output}
        [ -s {output} ] && [ "$(zcat {output} | head -c1 | wc -c)" -gt 0 ] \
          || {{ echo "[error] no duplicated k-mer regions written" >> {log}; exit 1; }}
        rm -rf {params.tmp}
        """


rule unsupported_kmers:
    """Truth 21-mers never seen in the child's HiFi reads: likely errors in the truth."""
    input:
        fa=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz",
        child=f"{KMERDB}/{{trio}}/child.meryl",
    output:
        f"{DERIVED}/{{ref}}.unsupported.bed.gz",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        k=MERYL_K,
        tmp=lambda w: f"{WORK}/{w.trio}/derived/tmp_err_{w.ref}",
        mem_gb=lambda w, resources: int(resources.mem_mb / 1000 * 0.8),
    log:
        "logs/strata_derived/{trio}_{ref}_unsupported.log",
    conda:
        "../envs/merqury.yaml"
    resources:
        runtime=6 * 60,
        mem_mb=64000,
    threads: 16
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        meryl count k={params.k} threads={threads} memory={params.mem_gb} output {params.tmp}/ref.meryl {input.fa} 2> {log}
        meryl difference output {params.tmp}/err.meryl {params.tmp}/ref.meryl {input.child} 2>> {log}
        meryl-lookup -bed -sequence {input.fa} -mers {params.tmp}/err.meryl 2>> {log} \
          | awk -F'\t' 'NF>=3 && $2 ~ /^[0-9]+$/ {{print $1"\t"$2"\t"$3}}' \
          | sort -k1,1 -k2,2n -S 8G -T {params.tmp} \
          | awk -F'\t' 'BEGIN{{OFS="\t"}} $1!=c || $2>e {{if(c!="")print c,s,e; c=$1;s=$2;e=$3; next}} $3>e{{e=$3}} END{{if(c!="")print c,s,e}}' \
          | gzip > {output}
        echo "[info] unsupported regions: $(zcat {output} | wc -l)" >> {log}
        rm -rf {params.tmp}
        """


rule derive_tracks:
    input:
        fa=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz",
        trf=f"{DERIVED}/{{ref}}.trf.ngs.gz",
        dups=f"{DERIVED}/{{ref}}.dups.bed.gz",
        hets=f"{DERIVED}/{{ref}}.hets.vcf.gz",
        err=f"{DERIVED}/{{ref}}.unsupported.bed.gz",
    output:
        beds=expand(f"{WORK}/{{{{trio}}}}/derived/{{{{ref}}}}/tracks/{{t}}.bed",
                    t=["satellite", "segdup", "str", "issues", "hets"]),
        summary=f"{SD_RES}/{{trio}}/tracks_{{ref}}.summary.tsv",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        outdir=lambda w: f"{WORK}/{w.trio}/derived/{w.ref}/tracks",
    log:
        "logs/strata_derived/{trio}_{ref}_tracks.log",
    conda:
        "../envs/derive.yaml"
    resources:
        runtime=3 * 60,
        mem_mb=48000,
    threads: 1
    shell:
        r"""
        python -I workflow/scripts/derive_tracks.py --fasta {input.fa} --trf {input.trf} \
            --dups {input.dups} --hets-vcf {input.hets} --unsupported {input.err} \
            --outdir {params.outdir} 2> {log}
        cp {params.outdir}/tracks_summary.tsv {output.summary}
        """


rule make_strata_derived:
    input:
        tracks=expand(f"{WORK}/{{{{trio}}}}/derived/{{{{ref}}}}/tracks/{{t}}.bed",
                      t=["satellite", "segdup", "str", "issues", "hets"]),
        fai=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz.fai",
    output:
        beds=expand(f"{WORK}/{{{{trio}}}}/strata_derived/{{{{ref}}}}/{{cat}}.bed",
                    cat=["issues", "satellite", "segdup", "str", "rest", "hets"]),
        summary=f"{SD_RES}/{{trio}}/strata_{{ref}}.summary.tsv",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        t=lambda w: f"{WORK}/{w.trio}/derived/{w.ref}/tracks",
        outdir=lambda w: f"{WORK}/{w.trio}/strata_derived/{w.ref}",
    log:
        "logs/strata_derived/{trio}_{ref}_make_strata.log",
    conda:
        "../envs/strata.yaml"
    resources:
        runtime=60,
        mem_mb=16000,
    threads: 1
    shell:
        r"""
        python -I workflow/scripts/make_strata.py --fai {input.fai} \
            --censat {params.t}/satellite.bed --segdup {params.t}/segdup.bed --str {params.t}/str.bed \
            --hets {params.t}/hets.bed --issues {params.t}/issues.bed --outdir {params.outdir} 2> {log}
        cp {params.outdir}/summary.tsv {output.summary}
        """


rule validate_strata:
    """HG002 only: how much of each official stratum do our own tracks recover?"""
    input:
        off=expand(f"{WORK}/{{{{trio}}}}/strata/{{{{ref}}}}/{{cat}}.bed",
                   cat=["issues", "satellite", "segdup", "str", "rest", "hets"]),
        der=expand(f"{WORK}/{{{{trio}}}}/strata_derived/{{{{ref}}}}/{{cat}}.bed",
                   cat=["issues", "satellite", "segdup", "str", "rest", "hets"]),
    output:
        f"{SD_RES}/{{trio}}/validation_{{ref}}.tsv",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        off=lambda w: f"{WORK}/{w.trio}/strata/{w.ref}",
        der=lambda w: f"{WORK}/{w.trio}/strata_derived/{w.ref}",
    resources:
        runtime=60,
        mem_mb=16000,
    threads: 1
    shell:
        "python -I workflow/scripts/compare_strata.py {params.off} {params.der} {wildcards.trio}:{wildcards.ref} {output}"


# ---------------------------------------------------------------- phasing analyses
PHASE_EXACT = "results/phase_exact"
PHASE_RUNS = "results/phase_runs"


def _calls(w, mode, hap):
    return f"{WORK}/{w.trio}/truth/{mode}.{hap}_vs_{w.ref}.calls.vcf.gz"


def _paf(w, mode, hap):
    return f"{WORK}/{w.trio}/truth/{mode}.{hap}_vs_{w.ref}.paf.gz"


def _fixed_hap(ref):
    return "hap1" if ref == "paternal" else "hap2"


rule phase_exact:
    """Differences where the assembly carries exactly the other parent's allele, per stratum
    (derived strata, so HG002 and KSA001 are judged the same way)."""
    input:
        beds=expand(f"{WORK}/{{{{trio}}}}/strata_derived/{{{{ref}}}}/{{cat}}.bed",
                    cat=["issues", "satellite", "segdup", "str", "rest"]),
        hets=f"{DERIVED}/{{ref}}.hets.vcf.gz",
        calls=lambda w: [_calls(w, w.mode, h) for h in HAPS],
        choice=lambda w: [] if w.mode == "trio" else [f"{SD_RES}/{w.trio}/{w.mode}.{w.ref}.hap_choice.tsv"],
    output:
        f"{PHASE_EXACT}/{{trio}}.{{mode}}.{{ref}}.tsv",
    wildcard_constraints:
        mode=MODE_RE,
        ref="paternal|maternal",
    params:
        strata=lambda w: f"{WORK}/{w.trio}/strata_derived/{w.ref}",
        cands=lambda w: " ".join(f"--cand {h}:{_calls(w, w.mode, h)}" for h in HAPS),
        sel=lambda w: (f"--fixed {_fixed_hap(w.ref)}" if w.mode == "trio"
                       else f"--choice {SD_RES}/{w.trio}/{w.mode}.{w.ref}.hap_choice.tsv"),
    log:
        "logs/phasing/{trio}_{mode}_{ref}_exact.log",
    conda:
        "../envs/strata.yaml"
    resources:
        runtime=60,
        mem_mb=16000,
    threads: 1
    shell:
        "python -I workflow/scripts/phase_exact.py --strata {params.strata} --hets-vcf {input.hets} "
        "--label {wildcards.trio}:{wildcards.mode}:{wildcards.ref} {params.cands} {params.sel} "
        "--out {output} 2> {log}"


rule phase_exact_table:
    input:
        expand(f"{PHASE_EXACT}/{{trio}}.{{mode}}.{{ref}}.tsv", trio=TRIOS, mode=MODES, ref=REF_HAPS),
    output:
        f"{PHASE_EXACT}/summary.tsv",
    shell:
        "head -1 {input[0]} > {output} && for f in {input}; do tail -n +2 $f; done >> {output}"


rule phase_runs:
    """Do trio and Hi-C differ from the reference in the same blocks, with the same breakpoints?"""
    input:
        hets=f"{DERIVED}/{{ref}}.hets.vcf.gz",
        beds=expand(f"{WORK}/{{{{trio}}}}/strata_derived/{{{{ref}}}}/{{cat}}.bed", cat=["issues", "satellite"]),
        trio=lambda w: [_calls(w, "trio", _fixed_hap(w.ref)), _paf(w, "trio", _fixed_hap(w.ref))],
        hic=lambda w: [f(w, "hic", h) for h in HAPS for f in (_calls, _paf)],
        choice=f"{SD_RES}/{{trio}}/hic.{{ref}}.hap_choice.tsv",
    output:
        summary=f"{PHASE_RUNS}/{{trio}}.{{ref}}.summary.tsv",
        shared=f"{PHASE_RUNS}/{{trio}}.{{ref}}.shared.tsv",
        trio_bed=f"{PHASE_RUNS}/{{trio}}.{{ref}}.trio.blocks.bed",
        hic_bed=f"{PHASE_RUNS}/{{trio}}.{{ref}}.hic.blocks.bed",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        strata=lambda w: f"{WORK}/{w.trio}/strata_derived/{w.ref}",
        prefix=lambda w: f"{PHASE_RUNS}/{w.trio}.{w.ref}",
        trio=lambda w: (f"trio:{_fixed_hap(w.ref)}={_calls(w, 'trio', _fixed_hap(w.ref))},"
                        f"{_paf(w, 'trio', _fixed_hap(w.ref))}:fixed={_fixed_hap(w.ref)}"),
        hic=lambda w: ("hic:" + ";".join(f"{h}={_calls(w, 'hic', h)},{_paf(w, 'hic', h)}" for h in HAPS)
                       + f":choice={SD_RES}/{w.trio}/hic.{w.ref}.hap_choice.tsv"),
    log:
        "logs/phasing/{trio}_{ref}_runs.log",
    conda:
        "../envs/strata.yaml"
    resources:
        runtime=2 * 60,
        mem_mb=24000,
    threads: 1
    shell:
        "python -I workflow/scripts/phase_runs.py --hets-vcf {input.hets} --strata {params.strata} "
        "--out {params.prefix} --mode '{params.trio}' --mode '{params.hic}' 2> {log}"


localrules: phase_exact_table
