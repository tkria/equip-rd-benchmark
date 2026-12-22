#!/bin/bash
# Extract the 140 HGDP genomes of the benchmark from the public HGDP statistically phased call set (Bergström et al.
# 2020), restricted to the analysis region, with the command chain used in the paper
# (research_code/scripts/it3/g7_extract_hgdp.sh):
#   view -r CONTIG -S SAMPLES --targets-file REGION | view --min-ac 1 --trim-alt-alleles
#   | norm --multiallelics -any --fasta-ref REF | view --min-ac 1 --trim-alt-alleles | view --targets-file REGION
#
# Usage: scripts/hgdp/extract.sh    (inputs from scripts/hgdp/fetch.sh in work/hgdp/downloads; output work/hgdp/cache)
# Environment: BCFTOOLS (default: bcftools on PATH; the paper used bcftools/htslib 1.24), JOBS (default 3).
set -euo pipefail
cd "$(dirname "$0")/../.."
: "${BCFTOOLS:=bcftools}"
: "${JOBS:=3}"
DL=work/hgdp/downloads
SRC=$DL/hgdp_wgs.20190516.statphase.autosomes.vcf.gz
REF=$DL/GRCh38_full_analysis_set_plus_decoy_hla.fa
SAMPLES=data/hgdp/samples.txt
OUT=work/hgdp/cache
REGIONS=work/hgdp/regions
for f in "$SRC" "$SRC.tbi" "$REF" "$REF.fai"; do [ -s "$f" ] || { echo "missing $f: run scripts/hgdp/fetch.sh" >&2; exit 2; }; done
mkdir -p "$OUT" "$REGIONS"
for c in $(seq -f "chr%g" 1 22); do
  [ -s "$REGIONS/$c.bed" ] || gzip -dc data/analysis_region.bed.gz | awk -v c="$c" '$1 == c' > "$REGIONS/$c.bed"
done
one() {
  c=$1; tmp="$OUT/backgrounds.$c.coding.vcf.gz.tmp"; dst="$OUT/backgrounds.$c.coding.vcf.gz"
  [ -s "$dst" ] && [ -s "$dst.tbi" ] && return 0
  "$BCFTOOLS" view -r "$c" -S "$SAMPLES" --targets-file "$REGIONS/$c.bed" -Ou "$SRC" \
  | "$BCFTOOLS" view --min-ac 1 --trim-alt-alleles -Ou \
  | "$BCFTOOLS" norm --multiallelics -any --fasta-ref "$REF" -Ou 2>/dev/null \
  | "$BCFTOOLS" view --min-ac 1 --trim-alt-alleles -Ou \
  | "$BCFTOOLS" view --targets-file "$REGIONS/$c.bed" -Oz -o "$tmp"
  mv "$tmp" "$dst" && "$BCFTOOLS" index -t "$dst"
  echo "  $c done"
}
export -f one; export BCFTOOLS SAMPLES OUT SRC REF REGIONS
seq -f "chr%g" 1 22 | xargs -P "$JOBS" -I{} bash -c 'one {}'
echo "extracted $(wc -l < "$SAMPLES" | tr -d " ") HGDP genomes -> $OUT"
