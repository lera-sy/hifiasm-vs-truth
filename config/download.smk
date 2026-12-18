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
        runtime=72 * 60,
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
            # Big files (~100 GB) over a flaky connection: keep resuming from where the
            # last attempt stopped (-C -) until curl finishes, up to 100 attempts.
            for attempt in $(seq 1 100); do
              if curl -fSL --retry 10 --retry-delay 30 --retry-all-errors -C - -o "$tmp" "{params.url}" 2>> {log}; then
                break
              fi
              echo "[attempt $attempt] interrupted at $(stat -c %s "$tmp" 2>/dev/null || echo 0) bytes, resuming in 60 s" >> {log}
              sleep 60
            done
            gzip -t "$tmp"
            ;;
          *)
            curl -fsSL --retry 10 --retry-delay 30 "{params.url}" | bgzip -@ {threads} > "$tmp" 2>> {log}
            ;;
        esac
        mv "$tmp" {output}
        """
