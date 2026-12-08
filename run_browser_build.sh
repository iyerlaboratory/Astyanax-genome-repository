#!/usr/bin/env bash
# Rebuild the website's data files (site_build/data/) from the pipeline outputs
# (chunks/, liftoff/, pass2/, align/). Takes about 5-10 minutes; needs only Python 3.
#   Step 1  surface gene index + transcript models   (browser_build/surface/, skipped if present)
#   Step 2  gene status in each cave genome          (browser_build/gene_status.json)
#   Step 3  gene regions incl. promoters             (browser_build/regions/)
#   Step 4  cave differences per gene                (browser_build/genevar/, finished chromosomes skipped)
#   Step 5  pack data for the website                (site_build/data/)
# The live site/ folder is never touched. When happy with the result:
#   rsync -a --delete site_build/data/ site/data/
#
# Usage (from the Astyanax folder):  bash run_browser_build.sh [--fresh]
#   --fresh   redo every step, including steps 1 and 4
set -euo pipefail
cd "$(dirname "$0")"
BB=browser_build
GFF=ncbi_dataset/data/GCF_023375975.1/genomic.gff

if [ "${1:-}" = "--fresh" ]; then
  rm -rf "$BB/surface" "$BB/genevar" "$BB/regions" "$BB/gene_status.json"
fi

echo "== Step 1: surface annotation $(date '+%H:%M:%S')"
if [ -s "$BB/surface/genes.json" ] && [ -s "$BB/surface/models.json" ]; then
  echo "already done, skipping"
else
  unzip -p raw/surface.zip "$GFF" | python3 "$BB/build_index.py"
  unzip -p raw/surface.zip "$GFF" | python3 "$BB/build_models.py"
fi

echo "== Step 2: gene status $(date '+%H:%M:%S')"
python3 "$BB/combine_liftoff_status.py"

echo "== Step 3: regions $(date '+%H:%M:%S')"
python3 "$BB/extract_regions.py"

echo "== Step 4: cave differences $(date '+%H:%M:%S')"
python3 "$BB/call_variants.py"

echo "== Step 5: site data $(date '+%H:%M:%S')"
python3 "$BB/build_site_data.py" site_build

echo "== Done $(date '+%H:%M:%S'). New data is in site_build/data/ (site/ unchanged)."
