"""Phase 5 — where do gaps and differences against the truth fall?

Only for trios with annotation tracks in config["strata"] (HG002: the Q100 v1.1 tracks).
  1. download centromere/satellite, segmental-duplication, homopolymer/microsatellite and
     heterozygous-site tracks (+ the truth's own low-confidence regions, if reachable)
  2. per truth haplotype, build non-overlapping strata (make_strata.py)
  3. per mode x truth haplotype, count gaps and differences per stratum, split differences
     at heterozygous sites (phasing-like) from the rest, and make 1 Mb windows
     (strata_stats.py)
"""

STRATA_TRIOS = sorted(config.get("strata", {}))
ANNOT = f"{WORK}/{{trio}}/annotation"
STRATA_RES = "results/strata"


rule download_annotation:
    output:
        censat=f"{ANNOT}/censat.bed",
        segdup=f"{ANNOT}/segdup.bed",
        str_=f"{ANNOT}/str.bed",
        hets_pat=f"{ANNOT}/hets_paternal.bed",
        hets_mat=f"{ANNOT}/hets_maternal.bed",
        issues=f"{ANNOT}/issues.bed",
    params:
        base=lambda w: config["strata"][w.trio]["base"],
        censat=lambda w: config["strata"][w.trio]["censat"],
        segdup=lambda w: config["strata"][w.trio]["segdup"],
        str_=lambda w: config["strata"][w.trio]["str"],
        hets_pat=lambda w: config["strata"][w.trio]["hets_paternal"],
        hets_mat=lambda w: config["strata"][w.trio]["hets_maternal"],
        issues=lambda w: " ".join(config["strata"][w.trio].get("issues", [])),
        tmp=lambda w: f"{WORK}/{w.trio}/annotation/tmp",
    log:
        "logs/strata/{trio}_download_annotation.log",
    conda:
        "../envs/strata.yaml"
    resources:
        runtime=2 * 60,
        mem_mb=8000,
    threads: 1
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.tmp}
        get() {{ curl -fsSL --retry 5 --retry-delay 20 "$1" -o "$2"; }}
        bb2bed() {{ get "$1" {params.tmp}/x.bb && bigBedToBed {params.tmp}/x.bb "$2"; }}
        get {params.base}/{params.censat} {output.censat}
        get {params.base}/{params.segdup} {output.segdup}
        get {params.base}/{params.str_} {output.str_}
        bb2bed {params.base}/{params.hets_pat} {output.hets_pat}
        bb2bed {params.base}/{params.hets_mat} {output.hets_mat}
        # The truth's own low-confidence regions: optional. Try each candidate URL;
        # if none is reachable, continue without (results then include them).
        : > {output.issues}
        for u in {params.issues}; do
          if bb2bed "$u" {output.issues} 2>> {log}; then echo "[info] issues track: $u" >> {log}; break; fi
        done
        [ -s {output.issues} ] || echo "[warn] issues track not found; truth low-confidence regions NOT excluded" >> {log}
        rm -rf {params.tmp}
        """


rule make_strata:
    input:
        censat=f"{ANNOT}/censat.bed",
        segdup=f"{ANNOT}/segdup.bed",
        str_=f"{ANNOT}/str.bed",
        hets=lambda w: f"{WORK}/{w.trio}/annotation/hets_{w.ref}.bed",
        issues=f"{ANNOT}/issues.bed",
        names=f"{WORK}/{{trio}}/reference/{{ref}}.names.tsv",
        fai=f"{WORK}/{{trio}}/reference/{{ref}}.fa.gz.fai",
    output:
        beds=expand(f"{WORK}/{{{{trio}}}}/strata/{{{{ref}}}}/{{cat}}.bed",
                    cat=["issues", "satellite", "segdup", "str", "rest", "hets"]),
        summary=f"{STRATA_RES}/{{trio}}/strata_{{ref}}.summary.tsv",
    wildcard_constraints:
        ref="paternal|maternal",
    params:
        hap=lambda w: w.ref.upper(),
        outdir=lambda w: f"{WORK}/{w.trio}/strata/{w.ref}",
    log:
        "logs/strata/{trio}_{ref}_make_strata.log",
    conda:
        "../envs/strata.yaml"
    resources:
        runtime=60,
        mem_mb=16000,
    threads: 1
    shell:
        r"""
        set -euo pipefail
        python -I workflow/scripts/make_strata.py --names {input.names} --fai {input.fai} \
            --hap {params.hap} --censat {input.censat} --segdup {input.segdup} --str {input.str_} \
            --hets {input.hets} --issues {input.issues} --outdir {params.outdir} 2> {log}
        cp {params.outdir}/summary.tsv {output.summary}
        awk '$1=="het_sites" && $2==0 {{print "[warn] no heterozygous sites matched the chromosome names" > "/dev/stderr"}}' \
            {output.summary} 2>> {log}
        """


def strata_cands(w):
    out = []
    for h in HAPS:
        out.append(f"{h}:{WORK}/{w.trio}/truth/{w.mode}.{h}_vs_{w.ref}.paf.gz"
                   f":{WORK}/{w.trio}/truth/{w.mode}.{h}_vs_{w.ref}.calls.vcf.gz"
                   f":{TRUTH_RES}/{w.trio}/{w.mode}.{h}_vs_{w.ref}.per_chrom.tsv")
    return " ".join(f"--cand {c}" for c in out)


# sset = which set of strata: 'strata' (official HG002 tracks) or 'strata_derived' (our own)
SSET_RE = "strata|strata_derived"


rule strata_stats:
    input:
        beds=expand(f"{WORK}/{{{{trio}}}}/{{{{sset}}}}/{{{{ref}}}}/{{cat}}.bed",
                    cat=["issues", "satellite", "segdup", "str", "rest", "hets"]),
        pafs=lambda w: [f"{WORK}/{w.trio}/truth/{w.mode}.{h}_vs_{w.ref}.paf.gz" for h in HAPS],
        vcfs=lambda w: [f"{WORK}/{w.trio}/truth/{w.mode}.{h}_vs_{w.ref}.calls.vcf.gz" for h in HAPS],
        per=lambda w: [f"{TRUTH_RES}/{w.trio}/{w.mode}.{h}_vs_{w.ref}.per_chrom.tsv" for h in HAPS],
    output:
        cat="results/{sset}/{trio}/{mode}.{ref}.categories.tsv",
        win="results/{sset}/{trio}/{mode}.{ref}.windows_1mb.tsv",
        choice="results/{sset}/{trio}/{mode}.{ref}.hap_choice.tsv",
    wildcard_constraints:
        sset=SSET_RE,
        mode=MODE_RE,
        ref="paternal|maternal",
    params:
        strata=lambda w: f"{WORK}/{w.trio}/{w.sset}/{w.ref}",
        cands=strata_cands,
        # trio: hap1 = paternal, hap2 = maternal by construction; other modes: best per chromosome
        fixed=lambda w: ("--fixed " + ("hap1" if w.ref == "paternal" else "hap2")) if w.mode == "trio" else "",
        label="{trio}:{mode}_vs_{ref}",
    log:
        "logs/{sset}/{trio}_{mode}_{ref}_stats.log",
    conda:
        "../envs/strata.yaml"
    resources:
        runtime=2 * 60,
        mem_mb=24000,
    threads: 1
    shell:
        r"""
        python -I workflow/scripts/strata_stats.py --strata {params.strata} --label {params.label} \
            --window 1000000 {params.cands} {params.fixed} \
            --out-cat {output.cat} --out-win {output.win} --out-choice {output.choice} 2> {log}
        """


rule strata_table:
    input:
        lambda w: [f"results/{w.sset}/{w.trio}/{m}.{r}.categories.tsv" for m in MODES for r in REF_HAPS],
    output:
        "results/{sset}/{trio}/strata_summary.tsv",
    wildcard_constraints:
        sset=SSET_RE,
    shell:
        "head -1 {input[0]} > {output} && for f in {input}; do tail -n +2 $f; done >> {output}"


localrules: strata_table
