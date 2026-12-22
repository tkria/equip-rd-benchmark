#!/bin/bash
# Maintainer step: cut the slim gnomAD v4.1 exome tables attached to the GitHub release (gnomAD data are CC0).
# Input: the research repository's coding panel (gnomAD v4.1 exome sites restricted to MANE v1.5 coding sequence,
# research_code/scripts/build_gnomad_af_panel.py). Output, per autosome: SNVs inside data/analysis_region.bed.gz with
# only the INFO fields the frequency rules read (AF, AC, AN; AF/AC/AN per gnomAD group; fafmax_faf95_max) and FILTER.
#
# Usage: tools/make_gnomad_slim.sh PANEL_DIR OUT_DIR      (PANEL_DIR holds gnomad.exomes.v4.1.chrN.af_panel.vcf.gz)
set -euo pipefail
cd "$(dirname "$0")/.."
: "${BCFTOOLS:=bcftools}"
: "${JOBS:=3}"
PANEL_DIR=$1; OUT=$2
mkdir -p "$OUT"
KEEP="INFO/AF,INFO/AC,INFO/AN,INFO/fafmax_faf95_max"
for g in afr amr asj eas fin mid nfe remaining sas; do KEEP="$KEEP,INFO/AF_$g,INFO/AC_$g,INFO/AN_$g"; done
one() {
  c=$1; dst="$OUT/gnomad.exomes.v4.1.$c.slim.vcf.gz"
  [ -s "$dst.tbi" ] && return 0
  "$BCFTOOLS" view -v snps -T data/analysis_region.bed.gz -Ou "$PANEL_DIR/gnomad.exomes.v4.1.$c.af_panel.vcf.gz" \
  | "$BCFTOOLS" annotate -x "^$KEEP" -Oz -o "$dst.tmp"
  mv "$dst.tmp" "$dst" && "$BCFTOOLS" index -t "$dst"
  echo "  $c done"
}
export -f one; export BCFTOOLS OUT PANEL_DIR KEEP
seq -f "chr%g" 1 22 | xargs -P "$JOBS" -I{} bash -c 'one {}'
(cd "$OUT" && shasum -a 256 gnomad.exomes.v4.1.chr*.slim.vcf.gz* > SHA256SUMS)
du -sh "$OUT"
