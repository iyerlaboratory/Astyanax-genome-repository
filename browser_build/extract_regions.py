"""Surface sequence regions shown in the browser, for each protein-coding gene on chromosomes 1-25.

Region per gene = union of
  * every exon of every transcript, +/- 300 bp (intron ends, for primers)
  * 10 kb upstream and 1 kb downstream of the gene
  * a 5' window around every transcript start site (TSS): -10,000 to +200 bp, in the
    direction of transcription. It holds the predicted promoter (-1000 to +200, the website's
    Promoters tab) and the 10 kb 5' region shown in the sequence viewer
Intervals closer than 50 bp are merged.

Inputs : browser_build/surface/genes.json, models.json, chunks/surface/chrN.fa
Output : browser_build/regions/chrN.json  {gene_id: [[start, end, sequence], ...]}
         (1-based inclusive surface coordinates; sequence case as in the FASTA: lower case = repeat-masked)
usage  : python3 browser_build/extract_regions.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHUNKS, REGIONS, SURFACE, load_json, dump_json, read_fasta_one

FLANK, UP, DOWN, MERGE = 300, 10000, 1000, 50
PROM_UP, PROM_DOWN = 10000, 200   # 5' window around each TSS

os.makedirs(REGIONS, exist_ok=True)
genes = load_json(os.path.join(SURFACE, 'genes.json'))
models = load_json(os.path.join(SURFACE, 'models.json'))

bychr = {}
for g in genes:
    if g['bt'] == 'protein_coding' and g['chr'] != 'Unknown':
        bychr.setdefault(g['chr'], []).append(g)

total = ngenes = 0
for c, gl in sorted(bychr.items(), key=lambda x: int(x[0])):
    seq = read_fasta_one(os.path.join(CHUNKS, 'surface', f'chr{c}.fa'))
    L = len(seq)
    clip = lambda a, b: [max(1, a), min(L, b)]
    out = {}
    for g in gl:
        plus = g['str'] != '-'
        if plus:
            iv = [clip(g['s'] - UP, g['s']), clip(g['e'], g['e'] + DOWN)]
        else:
            iv = [clip(g['s'] - DOWN, g['s']), clip(g['e'], g['e'] + UP)]
        for t in models.get(g['id'], []):
            for a, b in t['ex']:
                iv.append(clip(a - FLANK, b + FLANK))
            if t['ex']:
                if plus:
                    tss = min(a for a, _ in t['ex'])
                    iv.append(clip(tss - PROM_UP, tss + PROM_DOWN))
                else:
                    tss = max(b for _, b in t['ex'])
                    iv.append(clip(tss - PROM_DOWN, tss + PROM_UP))
        iv.sort()
        merged = [iv[0][:]]
        for a, b in iv[1:]:
            if a <= merged[-1][1] + MERGE:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out[g['id']] = [[a, b, seq[a - 1:b]] for a, b in merged]
        total += sum(b - a + 1 for a, b in merged)
        ngenes += 1
    dump_json(out, os.path.join(REGIONS, f'chr{c}.json'))
    print(f'chr{c}: {len(gl)} genes', flush=True)
print('genes', ngenes, 'total region Mb', round(total / 1e6, 1))
