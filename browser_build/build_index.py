"""Gene index from the surface RefSeq GFF -> browser_build/surface/genes.json
usage: python3 browser_build/build_index.py chunks/surface/chr*.gff chunks/surface/unplaced.gff
   or: unzip -p raw/surface.zip ncbi_dataset/data/GCF_023375975.1/genomic.gff | python3 browser_build/build_index.py
"""
import json, re, urllib.parse as up
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import SURFACE

# Input: RefSeq GFF file(s) given as arguments, or on stdin. "--out DIR" changes the output folder.
args = sys.argv[1:]
OUTDIR = SURFACE
if '--out' in args:
    i = args.index('--out'); OUTDIR = args[i + 1]; del args[i:i + 2]
os.makedirs(OUTDIR, exist_ok=True)
def gff_lines():
    if not args:
        yield from sys.stdin
    for path in args:
        with open(path) as fh:
            yield from fh
chrmap={}; genes={}; tx_product={}
def attrs(s): return {k:up.unquote(v) for k,v in (x.split('=',1) for x in s.strip(';').split(';') if '=' in x)}
for line in gff_lines():
    if line.startswith('#'): continue
    f=line.rstrip('\n').split('\t')
    if len(f)<9: continue
    seq,_,typ,st,en,_,strand,_,a=f
    if typ=='region':
        A=attrs(a)
        if 'chromosome' in A: chrmap[seq]=A['chromosome']
        continue
    if typ in('gene','pseudogene'):
        A=attrs(a); gid=A.get('ID','')
        dx=re.search(r'GeneID:(\d+)',A.get('Dbxref',''))
        genes[gid]=dict(id=dx.group(1) if dx else gid,sym=A.get('Name',''),desc=A.get('description',''),
            bt=A.get('gene_biotype',typ),seq=seq,s=int(st),e=int(en),str=strand,ntx=0)
    else:
        A=attrs(a); p=A.get('Parent','')
        if p in genes and typ in('mRNA','transcript','lnc_RNA','tRNA','rRNA','snRNA','snoRNA','ncRNA','primary_transcript','miRNA'):
            genes[p]['ntx']+=1
out=[]
for g in genes.values():
    g['chr']=chrmap.get(g['seq'],g['seq']); out.append(g)
out.sort(key=lambda g:(g['chr'].zfill(4) if g['chr'].isdigit() else 'z'+g['chr'],g['s']))
json.dump(out,open(os.path.join(OUTDIR,'genes.json'),'w'),separators=(',',':'))
from collections import Counter
print(len(out),'genes'); print(Counter(g['chr'] for g in out).most_common(30))
print(sum(1 for g in out if g['bt']=='protein_coding' and g['sym'].startswith('LOC')),'protein-coding with only LOC names')
