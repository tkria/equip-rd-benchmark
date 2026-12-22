#!/bin/bash
# Build the two iteration-3 background caches, restricted to the iteration-2 harmonised region:
#   data/interim/it3/backgrounds_1kg120/backgrounds.chrN.coding.vcf.gz   (120 1KG backgrounds)
#     = merge of the iteration-2 cache (YRI, CHB, CEU, FIN) and the SAS/AMR cache (PJL, MXL).
#       The 1KG NYGC phased panel has no no-calls, so a site absent from one cache is hom-ref
#       there and --missing-to-ref is exact. Samples ordered as in the iteration-3 manifest.
#   data/interim/it3/backgrounds_hgdp140/backgrounds.chrN.coding.vcf.gz  (140 HGDP backgrounds)
#     = one fresh extraction of all 140 samples with g7_extract_hgdp.sh (statphase has real
#       no-calls, so caches must NOT be merged with --missing-to-ref).
set -euo pipefail
cd "$(dirname "$0")/../.."
: "${BCFTOOLS:=$HOME/miniforge3/envs/equip-rd-tools/bin/bcftools}"
: "${JOBS:=3}"
REG=data/interim/iteration2_scaleup/callable/per_contig_regions
A=data/interim/iteration2_scaleup/backgrounds
S=data/interim/iteration2_scaleup/matched_n_5pop/sasamr/backgrounds
OUT1=data/interim/it3/backgrounds_1kg120; mkdir -p "$OUT1"
SAMPLES1=data/interim/it3/samples_1kg120.txt
cut -f2 data/manifests/it3/backgrounds_it3_1kg.tsv | tail -n +2 > "$SAMPLES1"
one() {
  c=$1; dst="$OUT1/backgrounds.$c.coding.vcf.gz"
  [ -s "$dst.tbi" ] && return 0
  "$BCFTOOLS" merge --missing-to-ref -m none -Ou "$A/backgrounds.$c.coding.vcf.gz" "$S/backgrounds.$c.coding.vcf.gz" 2>/dev/null \
  | "$BCFTOOLS" view -S "$SAMPLES1" --targets-file "$REG/$c.bed" -Ou \
  | "$BCFTOOLS" view --min-ac 1 --trim-alt-alleles -Oz -o "$dst.tmp"
  mv "$dst.tmp" "$dst" && "$BCFTOOLS" index -t "$dst"
}
export -f one; export BCFTOOLS OUT1 SAMPLES1 REG A S
seq -f "chr%g" 1 22 | xargs -P "$JOBS" -I{} bash -c 'one {}'
echo "1KG-120 cache done"
SAMPLES2=data/interim/it3/samples_hgdp140.txt
cut -f2 data/manifests/it3/backgrounds_it3_hgdp.tsv | tail -n +2 > "$SAMPLES2"
scripts/it3/g7_extract_hgdp.sh "$SAMPLES2" data/interim/it3/backgrounds_hgdp140
for f in data/interim/it3/backgrounds_hgdp140/hgdp.*.coding.vcf.gz; do
  b=$(basename "$f"); n=${b/hgdp./backgrounds.}
  [ -e "data/interim/it3/backgrounds_hgdp140/$n" ] || { ln -s "$b" "data/interim/it3/backgrounds_hgdp140/$n"; ln -s "$b.tbi" "data/interim/it3/backgrounds_hgdp140/$n.tbi"; }
done
echo "HGDP-140 cache done"
