#!/usr/bin/env bash
# Retrieve the NA19240 HPRC release2 assembly and its shipped annotation (~1.8 GB).
# The two external alignments (winnowmap BAM, minigraph-cactus chains) are also listed;
# the BAMs support ranged remote access via samtools, so they are NOT downloaded whole.
set -euo pipefail
cd "$(dirname "$0")/.."
B="https://s3-us-west-2.amazonaws.com/human-pangenomics/working/HPRC_PLUS/NA19240/assemblies/release2"
D=data/na19240
mkdir -p "$D"

echo "== haplotype FASTAs (bgzf, with .fai/.gzi for random access) =="
for h in mat pat; do
  for ext in fa.gz fa.gz.fai fa.gz.gzi; do
    f="NA19240_${h}_hprc_r2_v1.0.1.$ext"
    [ -s "$D/$f" ] || curl -fsS -o "$D/$f" "$B/$f"
    echo "  $f"
  done
done

echo "== assembly-side annotation (on NA19240's OWN coordinates) =="
for h in mat pat; do
  curl -fsS -o "$D/${h}.segdups_eichler.bed" \
    "$B/annotation/segdups/NA19240_${h}_hprc_r2_v1.0.1.segdups_eichler.bed"
  curl -fsS -o "$D/${h}.cenSat.bed" \
    "$B/annotation/censat/NA19240_${h}_hprc_r2_v1.0.1.cenSat.bed"
  for a in t2t_chromosomes.tsv chromAlias.txt gaps.bed; do
    curl -fsS -o "$D/${h}.$a" \
      "$B/annotation/chrom_assignment/NA19240_${h}_hprc_r2_v1.0.1.$a"
  done
  curl -fsS -o "$D/${h}_vs_CHM13.chain.gz" \
    "$B/annotation/chains/minigraph-cactus/NA19240_${h}_hprc_r2_v1.0.1_vs_CHM13.chain.gz"
  echo "  $h annotation"
done

cat <<'NOTE'

External alignments (NOT downloaded — query these remotely with samtools):
  $B/alignments/winnowmap/CHM13v2/NA19240.CHM13v2.hap1.sorted.bam   (~1.7 GB)
  $B/alignments/winnowmap/CHM13v2/NA19240.CHM13v2.hap2.sorted.bam   (~1.8 GB)
Ranged access is supported, e.g.:
  samtools view <url> chr1:1000000-1010000

Caveats established during the study:
  * t2t_chromosomes.tsv lists ONLY near-T2T sequences (15 of 65 mat, 14 of 64 pat). Use
    chromAlias.txt for the full contig->chromosome map; the "unassigned" set contains
    chromosome-scale contigs up to 192 Mb (~1 Gb total per haplotype).
  * NA19240 is female. There is no chrY in either haplotype.
NOTE
echo "Done. Data in $D ($(du -sh "$D" | cut -f1))."
