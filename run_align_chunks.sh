#!/usr/bin/env bash
# Base-level alignment of each cave chromosome to the matching surface chromosome,
# to find SNPs and indels (for conservation / primer design in the browser).
# Uses minimap2 (installed with Liftoff) in assembly-to-assembly mode (asm5, <~5% divergence)
# and writes the differences as a cs tag in gzipped PAF files.
# One chromosome at a time -> low memory. Safe to stop and re-run (finished ones are skipped).
#
# Usage (from the Astyanax folder, inside the liftoff conda env):
#   caffeinate -i bash run_align_chunks.sh [threads]      # default 4
set -uo pipefail
THREADS="${1:-4}"
ROOT="$(pwd)"; CH="$ROOT/chunks"; OUT="$ROOT/align"

for target in tinaja molino; do
  mkdir -p "$OUT/$target"
  for n in $(seq 1 25); do
    c="chr$n"; f="$OUT/$target/$c.paf.gz"
    if [ -s "$f" ]; then echo "[$target $c] already done, skipping"; continue; fi
    echo "[$target $c] started $(date '+%H:%M:%S')"
    if minimap2 -c -x asm5 --cs --secondary=no -t "$THREADS" \
         "$CH/surface/$c.fa" "$CH/$target/$c.fa" 2> "$OUT/$target/$c.log" \
       | gzip > "$f.part" && [ -s "$f.part" ]
    then
      mv "$f.part" "$f"
      echo "[$target $c] finished $(date '+%H:%M:%S')  ($(du -h "$f" | cut -f1))"
    else
      rm -f "$f.part"; echo "[$target $c] FAILED - see $OUT/$target/$c.log"; exit 1
    fi
  done
done
echo "=== Alignment complete for both cave genomes ==="
