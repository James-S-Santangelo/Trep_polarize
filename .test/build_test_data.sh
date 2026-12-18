#!/bin/bash
# Build the simulated test dataset (needs samtools, bgzip, tabix, bcftools and
# python3 with numpy on PATH, e.g. the htslib env):
#   .test/build_test_data.sh
# Writes .test/data/ and pre-seeds .test/results/ with compleasm's and
# Cactus's outputs (Apptainer and BUSCO downloads are not
# needed for the test run; see README "Testing").
set -euo pipefail
cd "$(dirname "$0")"
rm -rf data results logs
python3 simulate.py --outdir data --resultsdir results
samtools faidx data/reference.fa
for f in data/vcf/*.vcf; do bgzip -f "$f"; tabix -p vcf "$f.gz"; done
for f in data/normalized/*_normalized.vcf; do
    bcftools view -Ob -o "${f%.vcf}.bcf" --write-index=csi "$f" && rm "$f"
done
for f in data/normalized/*_duplicate_positions.txt; do bgzip -f "$f"; done
for sam in data/reads/*.sam data/panel_bams/*/*.sam; do
    samtools sort -o "${sam%.sam}.bam" "$sam"
    samtools index "${sam%.sam}.bam"
    rm "$sam"
done
for f in results/cactus/maf/*.maf; do gzip -f "$f"; done
# make the pre-seeded stage outputs look up to date (rerun-triggers: mtime)
touch results/species_tree/compleasm/*/summary.txt \
    results/species_tree/compleasm/*/*/* results/cactus/maf/*.maf.gz
echo "Test data in .test/data"
