#!/bin/bash
# Build the simulated test dataset (needs samtools, bgzip, tabix, bcftools and
# python3 with numpy on PATH, e.g. the htslib env):
#   .test/build_test_data.sh
# Writes .test/data/ and pre-seeds .test/results/ with the outputs of the
# species-tree and Cactus stages (Apptainer and BUSCO downloads are not
# needed for the test run; see README "Testing").
set -euo pipefail
cd "$(dirname "$0")"
rm -rf data results logs
python3 simulate.py --outdir data --resultsdir results
samtools faidx data/reference.fa
for f in data/vcf/*.vcf; do bgzip -f "$f"; tabix -p vcf "$f.gz"; done
for f in data/raw/*.vcf; do bgzip -f "$f"; done        # raw VCFs: not indexed, as upstream
for f in data/mosdepth/*/*.bed; do bgzip -f "$f"; tabix -C -p bed "$f.gz"; done
for sam in data/reads/*.sam; do
    samtools sort -o "${sam%.sam}.bam" "$sam"
    samtools index "${sam%.sam}.bam"
    rm "$sam"
done
for f in results/cactus/maf/*.maf; do gzip -f "$f"; done
# make the pre-seeded stage outputs look up to date (rerun-triggers: mtime)
touch results/species_tree/iqtree/scos.iqtree results/species_tree/sco_stats.tsv \
    results/species_tree/species_tree_rooted.nwk results/species_tree/patristic_distances.tsv \
    results/cactus/maf/*.maf.gz
echo "Test data in .test/data"
