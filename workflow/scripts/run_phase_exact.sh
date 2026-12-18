#!/usr/bin/env bash
# Exact-allele phasing errors per stratum, for every trio x mode x truth haplotype.
# Uses the derived strata (same definition for HG002 and KSA001). Run from the project folder.
set -euo pipefail
W="$VSC_SCRATCH_GPFS1/hvt/work"
OUT=results/phase_exact; mkdir -p "$OUT"
for t in HG002 KSA001; do for r in paternal maternal; do for m in trio hifi_only hic; do
  if [ "$m" = trio ]; then sel="--fixed $([ $r = paternal ] && echo hap1 || echo hap2)"
  else sel="--choice results/strata_derived/$t/$m.$r.hap_choice.tsv"; fi
  python -I workflow/scripts/phase_exact.py --strata "$W/$t/strata_derived/$r" \
    --hets-vcf "$W/$t/derived/$r.hets.vcf.gz" --label "$t:$m:$r" \
    --cand hap1:"$W/$t/truth/$m.hap1_vs_$r.calls.vcf.gz" \
    --cand hap2:"$W/$t/truth/$m.hap2_vs_$r.calls.vcf.gz" \
    $sel --out "$OUT/$t.$m.$r.tsv"
  echo "done $t $m $r"
done; done; done
head -1 "$OUT/HG002.trio.paternal.tsv" > "$OUT/summary.tsv"
for f in "$OUT"/HG0*.tsv "$OUT"/KSA*.tsv; do tail -n +2 "$f"; done >> "$OUT/summary.tsv"
echo "written $OUT/summary.tsv"
