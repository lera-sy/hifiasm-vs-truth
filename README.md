# hifiasm-vs-truth

**How close does a standard hifiasm assembly get to a finished human genome, and where does it fail?**

I assembled two public parent–child trios with [hifiasm](https://github.com/chhzh123/hifiasm) in all
three of its phasing modes, and compared every haplotype base by base with a finished
telomere-to-telomere (T2T) genome of the same person:

- **HG002** (GIAB), graded against the near-error-free **HG002 Q100 v1.1** genome, which was built from
  independent, much deeper data. This is the calibration.
- **KSA001**, the first public T2T genome from a Saudi individual (Kulmanov et al. 2024). The same
  pipeline, compared against the published KSA001 reference.

Everything runs as one Snakemake workflow on the VSC (KU Leuven) Slurm clusters.

## Key findings

1. **Outside repeats, trio and Hi-C phasing are equally accurate. Hi-C loses satellites.**
   Against the HG002 truth, both make about **17–19 differences per Mb** in ordinary sequence.
   Hi-C misses **~24%** of satellite DNA (centromeres, acrocentric arms) against **1–4%** for trio,
   and makes more errors in segmental duplications.
2. **The usual quality score cannot see phasing errors.** Merqury gives all three modes the same
   QV (~71). Against the real genome, trio is QV ~47, Hi-C ~43 and HiFi-only ~33. In HiFi-only,
   **~98%** of differences outside repeats match the other parent's allele exactly (~80% as single-base
   swaps alone): almost every error is a parent mix-up.
3. **In a daughter, trio mode lost about half of the father's X chromosome.** KSA001's paternal
   haplotype covers only **53%** of the paternal X in trio mode, against **99.6%** with Hi-C from the
   same HiFi reads. A father has one X, so his X is at half depth in his short reads. HG002, a son,
   cannot show this, because a son inherits his father's Y.
4. **Noisy parental data cost trio mode its advantage.** In HG002, trio has the fewest phasing
   differences (~3 per 1,000 het SNVs, vs ~7 for Hi-C). In KSA001, whose father's reads carry a
   uniform Q30 score (consistent with the reduced-quality SRA Lite format), trio rises to ~9.5 and
   is no better than Hi-C (~8.6). The parental k-mer score (yak) cannot reveal this: it scores the
   near-perfect HG002 reference like our assembly, so it mostly measures the parents' data.

> **Wording.** For HG002 the truth is independent, so differences are *errors*. For KSA001 the
> reference was built from the same HiFi reads (plus ultra-long nanopore reads, with a different
> assembler), so differences are reported as *differences against the reference*: either side
> could be wrong.

### 1. Where the HG002 assemblies fail

![HG002 per stratum](results/figures/fig1_hg002_strata.png)

Strata come from the official Q100 annotation: centromeric satellites, segmental duplications,
homopolymers ≥10 bp, and the rest. The truth's own low-confidence regions are excluded. Outside
them, trio covers **99.5% / 99.8%** of the paternal / maternal truth. Most of what trio misses is
satellite: 8.9 of 14.4 Mb on the paternal side.

### 2. Merqury vs reality

![QV](results/figures/fig2_qv.png)

Merqury estimates QV from k-mers in the reads, without a reference. It checks whether a sequence
occurs in the reads, not which parent it came from, so a correct sequence on the wrong haplotype
is invisible to it.

### 3. The lost paternal X

![KSA001 chrX](results/figures/fig3_ksa001_chrX.png)

This accounts for ~70 of the ~82 Mb that KSA001's trio paternal haplotype is missing. The maternal
haplotype stays clean (24 differences/Mb against the maternal X), so the father's X was not mixed
into it; it was dropped from both.

### 4. Phasing against the reference

![phasing](results/figures/fig4_phasing.png)

**a.** For every heterozygous SNV of the truth (outside satellites and the truth's low-confidence
regions, in sequence the assembly covers): does the assembly carry exactly the other parent's base?

| per 1,000 het SNVs | HG002 | KSA001 |
|---|---|---|
| Trio (paternal / maternal) | 2.7 / 3.1 | 9.0 / 10.0 |
| Hi-C (paternal / maternal) | 6.1 / 8.3 | 9.1 / 8.0 |

Differences that are *not* at het sites are similar in both genomes (~4–5 per Mb outside repeats),
so the KSA001 excess is specifically about which parent an allele belongs to.

Is the KSA001 reference itself wrongly phased? If it had swapped parents over a stretch, trio and
Hi-C would both disagree with it over that whole stretch, with the same start and end. They rarely
do: of 469–576 trio blocks (≥5 consecutive differing het SNVs), only **16–23** appear in Hi-C with
the same breakpoints. So there is no clear sign of phasing errors in the reference, though these
tests cannot exclude them.

**b.** yak's hamming error for the reference haplotypes and for our trio assemblies, both scored
against the same parental k-mers.

### What this means in practice

- **With good parental data, trio phasing is best.** With poor parental data (low depth, flat base
  qualities), it loses its advantage, and it fails on the father's X in daughters. Hi-C does not
  depend on the parents.
- **Hi-C phasing struggles in satellites.** Short Hi-C reads cannot be placed uniquely in long
  near-identical arrays, so they carry no phasing signal there.
- **Never judge phasing by Merqury QV or completeness alone.** Use parent-specific measures
  (switch/hamming error), and check them against a known-good genome to learn their floor for
  your parental data.

## Data

| | Child HiFi | Parents (short reads) | Truth / reference |
|---|---|---|---|
| **HG002** | PacBio Revio, PRJNA1028149 (SRR26402938) | HG003/HG004 NovaSeq, precisionFDA Truth Challenge V2 | HG002 Q100 v1.1: GCA_018852605.3 (pat), GCA_018852615.3 (mat) |
| **KSA001** | PacBio HiFi, PRJNA891101 (SRR21927833) | SRR29095922 (father), SRR29122519 (mother) | GCA_037177555.1 (pat), GCA_037177635.1 (mat) |

Both trios also have Hi-C reads (HG002: HPRC S3; KSA001: SRR29092487). All runs are listed in
`config/units.tsv`.

**Matched input.** Both children were downsampled to 30× HiFi and 30× Hi-C. All four parents were
downsampled to 23× short reads, the lowest depth available. Differences between the trios therefore
reflect the genomes and data quality, not the amount of data. KSA001's HiFi reads are longer
(read N50 18.1 vs 17.0 kb) and more accurate (97% vs 92% of bases ≥ Q30), which is why its
assemblies are more contiguous (NG50 52–90 Mb vs 40–50 Mb).

## Method

| Phase | What | Main tools |
|---|---|---|
| 0 | Download, downsample to matched depth, read QC | curl, rasusa, seqkit |
| 1 | Truth haplotypes from NCBI | NCBI datasets, samtools |
| 2 | Assembly in three modes: HiFi-only, trio (parental k-mers), Hi-C | hifiasm 0.25, yak |
| 3 | Reference-free evaluation: contiguity, phasing, QV, completeness, gene completeness | yak trioeval, Merqury, compleasm |
| 4 | Every haplotype aligned to both truth haplotypes; SNVs/indels called | minimap2 (asm5), paftools.js |
| 5 | Gaps and differences per stratum, in 1 Mb windows | own scripts |
| 5b | Our own strata for KSA001 (no published repeat/het annotation), validated on HG002 | TRF, meryl, minimap2 |
| 6 | Phasing differences by exact allele; shared blocks between trio and Hi-C; the references scored with parental k-mers | own scripts, yak |

**Derived annotation (5b).** KSA001 has no published centromere, segmental-duplication or
heterozygous-site tracks, so the workflow builds them the same way for both genomes:

- tandem repeat arrays ≥10 kb from TRF as satellites
- regions of repeated 31-mers as duplications
- homopolymers ≥10 bp
- truth k-mers absent from the child's reads as low-confidence regions
- differences between the two truth haplotypes as het sites

On HG002 these recover the official tracks well for satellites, homopolymers and low-confidence
regions (precision 0.97–0.99, recall 0.67–0.92). The duplication track is ~3× too broad
(precision 0.29): it is really "multi-copy sequence". KSA001 is therefore only ever compared with
HG002 analysed with the same derived tracks.

## Limitations

- One individual per trio. Nothing here is a statement about a population.
- The KSA001 reference shares its HiFi reads with our assemblies, so shared read errors are
  invisible, and agreement between trio and Hi-C is not fully independent evidence.
- The paternal-X explanation (half-depth, flat-quality paternal k-mers) fits all observations but
  was not tested directly, e.g. by counting paternal-specific k-mers on X.
- For indels in homopolymers, a sequencing error can look exactly like the other parent's allele,
  so phasing measures here use SNVs.
- The `diffs_at_het` / `phasing_like_per_mb` columns in `results/strata*/` count any difference that touches
  a het site. That is a cruder measure, superseded by the exact-allele tables in `results/phase_exact/` and
  `results/phase_runs/`.
- Open: HG002's Hi-C hap2 is ~230 Mb larger than hap1. X/Y placement explains only part of it.

## Running it

Built for VSC KU Leuven (wICE / Mindwell). It should run on any Slurm cluster after editing
`profiles/vsc/config.yaml`.

```bash
# once: a Snakemake environment
conda create -n snakemake -c conda-forge -c bioconda snakemake snakemake-executor-plugin-slurm pandas

# set your Slurm account (replace YOUR_SLURM_ACCOUNT) in
#   profiles/vsc/config.yaml  and  slurm/run_snakemake.slurm
# scratch/data locations come from $VSC_SCRATCH_LUSTRE1, $VSC_SCRATCH_GPFS1, $VSC_DATA (config/config.yaml)

snakemake <target> --profile profiles/vsc -n                    # dry run
sbatch --clusters=wice slurm/run_snakemake.slurm <target>       # real run; the controller is itself a Slurm job
```

| Target | Produces |
|---|---|
| `assemble` | 3 modes × 2 haplotypes × 2 trios |
| `evaluate` | contiguity, yak, Merqury, compleasm (`results/eval/`) |
| `truth` | alignment to both truth haplotypes (`results/truth/`) |
| `strata` | HG002 per-stratum results with the official annotation (`results/strata/`) |
| `strata_derived` | both trios with the derived annotation + validation (`results/strata_derived/`) |
| `phasing` | exact-allele phasing, shared blocks, reference yak scores (`results/phase_exact/`, `results/phase_runs/`) |
| `figures` | the figures above, from `results/` only |

Compute used, per trio: hifiasm HiFi-only ~2 h / 82 GB; trio ~11 min / 56 GB, reusing the HiFi-only
graph; Hi-C ~2.3 h / 160 GB. Large intermediate files stay on cluster scratch. Only small tables
are in `results/`.

## Layout

```
workflow/   Snakefile, rules/, envs/, scripts/
config/     config.yaml (paths, coverage, accessions, annotation URLs), units.tsv (read runs)
profiles/   Slurm profile for VSC
slurm/      controller job script
results/    summary tables and figures
```

## References

- Van Belleghem SM, et al. (2026) Understanding distributed genomes: assessing the evidence from animal
  pangenomes. *Trends in Genetics*. doi:10.1016/j.tig.2026.10.005. Its reporting dimensions (phasing quality,
  evidence for unresolved regions, separating technical from biological absence) frame this analysis.
- Kulmanov M, et al. (2024) A reference quality, fully annotated diploid genome from a Saudi individual.
  *Scientific Data* 11. doi:10.1038/s41597-024-04121-2
- HG002 Q100 genome: "A complete diploid human genome benchmark for personalized genomics" (2025),
  bioRxiv doi:10.1101/2025.09.21.677443
- Tools: hifiasm (Cheng et al.), yak and minimap2/paftools (H. Li), Merqury and meryl (Rhie et al.),
  compleasm, Tandem Repeats Finder (Benson), rasusa, seqkit, Snakemake.

## Acknowledgements

Thanks to Prof. Steven Van Belleghem (KU Leuven) for suggesting Hi-C, and for advice on how to test
the reference's phasing.
