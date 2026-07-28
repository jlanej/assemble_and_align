#!/usr/bin/env bash
# Retrieve the reference data the prototypes need (~4 GB). Idempotent.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/ucsc data/giab data/seq

echo "== UCSC GRCh38 annotation tracks =="
for f in genomicSuperDups.txt.gz rmsk.txt.gz simpleRepeat.txt.gz gap.txt.gz \
         ncbiRefSeqSelect.txt.gz refGene.txt.gz; do
  [ -s "data/ucsc/$f" ] || curl -fsS -o "data/ucsc/$f" \
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/$f"
  echo "  $f"
done
[ -s data/ucsc/hg38.chrom.sizes ] || curl -fsS -o data/ucsc/hg38.chrom.sizes \
  "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes"

echo "== GIAB HG002 CMRG v1.00 truth =="
B="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38"
for f in SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.bed \
         SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz \
         StructuralVariant/HG002_GRCh38_CMRG_SV_v1.00.bed \
         StructuralVariant/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz; do
  o="data/giab/$(basename "$f")"
  [ -s "$o" ] || curl -fsS -o "$o" "$B/$f"
  echo "  $(basename "$f")"
done

echo "== Reference sequence: GRCh38 (hg38) and T2T-CHM13v2.0 (hs1) =="
for g in hg38 hs1; do
  if [ ! -s "data/seq/$g.fa.bgz" ]; then
    curl -fsS -o "data/seq/$g.fa.gz" \
      "https://hgdownload.soe.ucsc.edu/goldenPath/$g/bigZips/$g.fa.gz"
    gzip -dc "data/seq/$g.fa.gz" | bgzip -@ 4 > "data/seq/$g.fa.bgz"
    samtools faidx "data/seq/$g.fa.bgz"
    rm -f "data/seq/$g.fa.gz"
  fi
  echo "  $g: $(cut -f1 "data/seq/$g.fa.bgz.fai" | wc -l | tr -d ' ') sequences"
done

echo "Done. Data in ./data ($(du -sh data | cut -f1))."
