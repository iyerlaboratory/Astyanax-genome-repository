"""Transcript models (exons, CDS) from the surface RefSeq GFF -> browser_build/surface/models.json
usage: python3 browser_build/build_models.py chunks/surface/chr*.gff chunks/surface/unplaced.gff
   or: unzip -p raw/surface.zip ncbi_dataset/data/GCF_023375975.1/genomic.gff | python3 browser_build/build_models.py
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
def attrs(s): return {k:up.unquote(v) for k,v in (x.split('=',1) for x in s.strip(';').split(';') if '=' in x)}
genes={}; tx={}
TX=('mRNA','transcript','lnc_RNA','tRNA','rRNA','snRNA','snoRNA','ncRNA','primary_transcript','miRNA','misc_RNA','V_gene_segment','C_gene_segment')
for line in gff_lines():
    if line[0]=='#': continue
    f=line.rstrip('\n').split('\t')
    if len(f)<9: continue
    typ=f[2]
    if typ in('gene','pseudogene'):
        A=attrs(f[8]); dx=re.search(r'GeneID:(\d+)',A.get('Dbxref',''))
        genes[A['ID']]=dict(id=dx.group(1) if dx else A['ID'],tx=[])
    elif typ in TX:
        A=attrs(f[8]); p=A.get('Parent','')
        t=dict(acc=A.get('transcript_id',A.get('Name',A['ID'])),type=typ,prod=A.get('product',''),ex=[],cds=[],pid='')
        tx[A['ID']]=t
        if p in genes: genes[p]['tx'].append(t)
    elif typ in('exon','CDS'):
        A=attrs(f[8]); p=A.get('Parent','')
        if p in tx:
            t=tx[p]; seg=[int(f[3]),int(f[4])]
            if typ=='exon': t['ex'].append(seg)
            else: t['cds'].append(seg); t['pid']=A.get('protein_id',t['pid'])
        elif p in genes and typ=='exon':  # exon directly under gene (e.g. pseudogenes)
            g=genes[p]
            if not g['tx']: g['tx'].append(dict(acc='',type='exon-only',prod='',ex=[],cds=[],pid=''))
            g['tx'][0]['ex'].append([int(f[3]),int(f[4])])
out={}
for g in genes.values():
    for t in g['tx']: t['ex'].sort(); t['cds'].sort()
    out[g['id']]=g['tx']
json.dump(out,open(os.path.join(OUTDIR,'models.json'),'w'),separators=(',',':'))
n=sum(len(v) for v in out.values()); print(len(out),'genes',n,'transcripts')
pc=[v for v in out.values() if any(t['type']=='mRNA' for t in v)]
print(len(pc),'genes with mRNA; mean isoforms',round(sum(len(v) for v in pc)/len(pc),2))
