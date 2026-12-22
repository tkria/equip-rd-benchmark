#!/bin/bash
# Gate G7: extract HGDP (Bergström 2020 statphase) coding backgrounds for a sample list, with the
# exact command chain recorded in the iteration-2 Oceanian cache headers:
#   view -r CONTIG -S SAMPLES --targets-file REGION | view --min-ac 1 --trim-alt-alleles
#   | norm --multiallelics -any --fasta-ref REF | view --min-ac 1 --trim-alt-alleles
#   | view --targets-file REGION -Oz
# Usage: g7_extract_hgdp.sh SAMPLES_TXT OUT_DIR [CONTIG ...]   (default: chr1..chr22)
set -euo pipefail
cd "$(dirname "$0")/../.."
: "${BCFTOOLS:=$HOME/miniforge3/envs/equip-rd-tools/bin/bcftools}"
: "${JOBS:=3}"
SAMPLES=$1; OUT=$2; shift 2
CONTIGS=("$@"); [ ${#CONTIGS[@]} -gt 0 ] || CONTIGS=($(seq -f "chr%g" 1 22))
SRC=data/interim/oceanian_out_of_reference_v1/statphase_probe/hgdp_wgs.20190516.statphase.autosomes.vcf.gz
REF=data/raw/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa
REGIONS=data/interim/iteration2_scaleup/callable/per_contig_regions
mkdir -p "$OUT"
one() {
  c=$1; tmp="$OUT/hgdp.$c.coding.vcf.gz.tmp"; dst="$OUT/hgdp.$c.coding.vcf.gz"
  [ -s "$dst" ] && [ -s "$dst.tbi" ] && return 0
  "$BCFTOOLS" view -r "$c" -S "$SAMPLES" --targets-file "$REGIONS/$c.bed" -Ou "$SRC" \
  | "$BCFTOOLS" view --min-ac 1 --trim-alt-alleles -Ou \
  | "$BCFTOOLS" norm --multiallelics -any --fasta-ref "$REF" -Ou 2>/dev/null \
  | "$BCFTOOLS" view --min-ac 1 --trim-alt-alleles -Ou \
  | "$BCFTOOLS" view --targets-file "$REGIONS/$c.bed" -Oz -o "$tmp"
  mv "$tmp" "$dst" && "$BCFTOOLS" index -t "$dst"
}
export -f one; export BCFTOOLS SAMPLES OUT SRC REF REGIONS
printf '%s\n' "${CONTIGS[@]}" | xargs -P "$JOBS" -I{} bash -c 'one {}'
echo "done: ${#CONTIGS[@]} contigs -> $OUT"
