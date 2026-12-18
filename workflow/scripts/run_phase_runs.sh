#!/usr/bin/env bash
# Shared phasing-difference blocks between trio and Hi-C, per trio and truth haplotype.
# Same derived tracks for HG002 and KSA001. Run from the project folder.
set -euo pipefail
W="$VSC_SCRATCH_GPFS1/hvt/work"
OUT=results/phase_runs; mkdir -p "$OUT"
for t in HG002 KSA001; do for r in paternal maternal; do
  h=$([ $r = paternal ] && echo hap1 || echo hap2)
  T="$W/$t/truth"
  python -I workflow/scripts/phase_runs.py --hets-vcf "$W/$t/derived/$r.hets.vcf.gz" \
    --strata "$W/$t/strata_derived/$r" --out "$OUT/$t.$r" \
    --mode "trio:$h=$T/trio.${h}_vs_$r.calls.vcf.gz,$T/trio.${h}_vs_$r.paf.gz:fixed=$h" \
    --mode "hic:hap1=$T/hic.hap1_vs_$r.calls.vcf.gz,$T/hic.hap1_vs_$r.paf.gz;hap2=$T/hic.hap2_vs_$r.calls.vcf.gz,$T/hic.hap2_vs_$r.paf.gz:choice=results/strata_derived/$t/hic.$r.hap_choice.tsv"
  echo "done $t $r"
done; done
for f in "$OUT"/*.summary.tsv; do echo "== $(basename $f .summary.tsv)"; column -t "$f"; done > "$OUT/all_summary.txt"
for f in "$OUT"/*.shared.tsv; do echo "== $(basename $f .shared.tsv)"; column -t "$f"; done >> "$OUT/all_summary.txt"
echo "written $OUT/all_summary.txt"
