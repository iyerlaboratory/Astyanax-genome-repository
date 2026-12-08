"""Classify every surface gene in each cave genome, from the two Liftoff passes.

  same_chr                 placed by pass 1 (on the cave chromosome with the same number)
  relocated                not placed by pass 1, found by the genome-wide pass 2
  placed_from_unplaced     surface gene on an unplaced scaffold, found by pass 2
  ..._overlaps_other       pass-2 placement overlaps a pass-1 gene of the same biotype (low confidence)
  not_found                found by neither pass (loss candidate)

Extra copies (extra_copy_number > 0) are ignored; tRNA and rRNA genes are skipped.

Inputs : browser_build/surface/genes.json, liftoff/<cave>/chr*.gff3_polished,
         pass2/<cave>/pass2.gff3_polished, chunks/<cave>/chrom_ids.tsv
Output : browser_build/gene_status.json
         {cave: {gene_id: [kind, cave_seq, start, end, strand(+1/-1), pass(1/2)]}}  ('not_found' -> [kind])
usage  : python3 browser_build/combine_liftoff_status.py
"""
import collections, glob, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CAVES, LIFTOFF, PASS2, STATUS, SURFACE, load_json, dump_json

genes = load_json(os.path.join(SURFACE, 'genes.json'))
G = {g['id']: g for g in genes}
GENEID = re.compile(r'GeneID:(\d+)')
EXTRA = re.compile(r'extra_copy_number=[1-9]')


def gene_lines(path):
    with open(path) as f:
        for l in f:
            if l[0] == '#':
                continue
            p = l.split('\t')
            if len(p) < 9 or p[2] not in ('gene', 'pseudogene') or EXTRA.search(p[8]):
                continue
            m = GENEID.search(p[8])
            if m:
                yield m.group(1), p[0], int(p[3]), int(p[4]), (1 if p[6] == '+' else -1)


res = {}
for cave, _ in CAVES:
    p1 = {}
    p1iv = collections.defaultdict(list)
    for f in sorted(glob.glob(os.path.join(LIFTOFF, cave, 'chr*.gff3_polished'))):
        for gid, s, a, b, st in gene_lines(f):
            p1[gid] = (s, a, b, st)
            p1iv[s].append((a, b, gid))
    p2 = {}
    for gid, s, a, b, st in gene_lines(os.path.join(PASS2, cave, 'pass2.gff3_polished')):
        p2[gid] = (s, a, b, st)

    cls = {}
    for g in genes:
        if g['bt'] in ('tRNA', 'rRNA'):
            continue
        i = g['id']
        if i in p1:
            cls[i] = ['same_chr', *p1[i], 1]
        elif i in p2:
            s, a, b, st = p2[i]
            kind = 'placed_from_unplaced' if g['chr'] == 'Unknown' else 'relocated'
            if any(x[0] <= b and x[1] >= a and G.get(x[2], {}).get('bt') == g['bt'] for x in p1iv.get(s, [])):
                kind += '_overlaps_other'
            cls[i] = [kind, s, a, b, st, 2]
        else:
            cls[i] = ['not_found']
    res[cave] = cls
    pc = [g for g in genes if g['bt'] == 'protein_coding']
    print(f'{cave} protein-coding ({len(pc)}):', dict(collections.Counter(cls[g["id"]][0] for g in pc)))

dump_json(res, STATUS)
print('wrote', STATUS)
