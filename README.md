# hifiasm-vs-truth

**How close does a standard HiFi + trio assembly pipeline get to a finished human genome — and where does it fail?**

- **Part 1 — calibration (HG002).** Assemble the GIAB HG002 trio with hifiasm and grade the result against the
  near-error-free HG002 Q100 v1.1 genome: not only QV and completeness, but where the errors and gaps sit
  (centromeres, segmental duplications, rDNA, MHC, medically relevant genes).
- **Part 2 — application (KSA001).** Run the identical pipeline on the public Saudi trio KSA001 and compare it with the
  curated KSA001 reference, using the Part 1 error map to separate pipeline failures from real differences.

> Status: Phase 0 (data staging). Results will appear here.

## Design choices
- **Matched coverage.** Both children are downsampled to the same HiFi depth (30×) and all four parents to the same
  short-read depth (23×, the lowest parent available), so differences between trios reflect the genomes, not the data.
- **Same code path for both trios.** Reads and reference haplotypes are listed in `config/` and fetched by accession;
  adding a trio is one more set of rows.

## Layout
```
workflow/        Snakefile, rules/, envs/, scripts/
config/          config.yaml (paths, coverage, accessions), units.tsv (read runs)
profiles/vsc/    Slurm profile for VSC KU Leuven (wICE / Mindwell)
slurm/           controller job script
results/         small summary tables and figures (large files stay on the cluster)
```

## Running on VSC
```bash
# one-time: snakemake environment in $VSC_DATA
conda create -n snakemake -c conda-forge -c bioconda snakemake snakemake-executor-plugin-slurm pandas

# 1. list available runs and fill config/units.tsv
python -I workflow/scripts/fetch_ena_manifest.py config/config.yaml

# 2. dry run, then the real run (controller runs as its own long Slurm job)
sbatch --clusters=wice slurm/run_snakemake.slurm -n
sbatch --clusters=wice slurm/run_snakemake.slurm
```

## Data
| Trio | Child HiFi | Parent short reads | Truth / comparison |
|---|---|---|---|
| HG002 (GIAB) | PacBio Revio, PRJNA1028149 | HG003/HG004 Illumina, precisionFDA Truth Challenge V2 | HG002 Q100 v1.1 (GCA_018852605.3 pat, GCA_018852615.3 mat) |
| KSA001 | PacBio HiFi, PRJNA891101 | Illumina, PRJNA891101 | KSA001 (GCA_037177555.1 pat, GCA_037177635.1 mat) |

## Caveats
- Single individuals: patterns in HG002 or KSA001 are not claims about any population.
- The HG002 Q100 and KSA001 references were built partly from HiFi reads of the same individuals, so the comparison
  is not fully independent of the input data.
