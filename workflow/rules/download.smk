"""Download raw reads. Raw files are temp(): Snakemake deletes them once downsampling
has finished, which keeps scratch usage low. Run with --notemp to keep them."""


rule download_read:
    output:
        temp(f"{RAW}/{{trio}}/{{role}}/{{unit}}_{{read}}.fq.gz"),
    params:
        url=unit_url,
    log:
        "logs/download/{trio}_{role}_{unit}_{read}.log",
    conda:
        "../envs/download.yaml"
    resources:
        runtime=24 * 60,
        mem_mb=4000,
    threads: 4
    shell:
        # FASTQ(.gz) is saved as-is; BAM/CRAM (how some HiFi runs are submitted) is converted.
        r"""
        set -euo pipefail
        tmp="{output}.part"
        case "{params.url}" in
          *.bam|*.cram)
            curl -fsSL --retry 10 --retry-delay 30 "{params.url}" \
              | samtools fastq -@ {threads} - 2>> {log} \
              | bgzip -@ {threads} > "$tmp"
            ;;
          *.gz)
            curl -fSL --retry 10 --retry-delay 30 -C - -o "$tmp" "{params.url}" 2>> {log}
            gzip -t "$tmp"
            ;;
          *)
            curl -fsSL --retry 10 --retry-delay 30 "{params.url}" | bgzip -@ {threads} > "$tmp" 2>> {log}
            ;;
        esac
        mv "$tmp" {output}
        """
