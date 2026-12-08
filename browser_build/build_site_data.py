"""Package everything into the data files the website reads (all gzip+base64 JSON, see common.pack).
(Raw .gz files would be 25% smaller, but claude.ai artifacts do not serve .gz or other binary data
files, so the base64 text form is kept.)

  data/chrN_k.json   gene shards, 120 genes each, "pooled" so overlapping sequence is stored once:
                     {pool: [[start, end, seq], ...]       merged surface sequence of all genes in the shard
                      gaps: {t|m|p: [[start, end], ...]}   cave-unaligned runs inside the pool
                      var:  [[dpos, kind, x, mask(, ref)]] all cave differences, sorted; dpos = position minus
                            the previous one; x = alt (S, I) or deleted length (D); mask bit 1 t, 2 m, 4 p;
                            ref only when it differs from the surface sequence in the pool
                      genes: {gene_id: {tx, iv: [[start, end], ...]}}}
                     A gene's own data (its segs, and per cave the gaps clipped to its iv and the
                     differences inside its iv) is rebuilt from the pool by the page (expandShard);
                     unpool() below does the same and every shard is checked against the original.
  data/index.json    one row per protein-coding gene (search list + summary columns, see INDEX_FIELDS)
  data/context.json  {chrlen: {N: length}, genes: [[id, symbol, chr, start, end, strand, kind], ...]}
                     every surface gene on chromosomes 1-25; kind: see KIND
  data/caveloc.json  {t|m|p: {gene_id: [cave chr number or scaffold, start, end, strand, pass]}}
                     pass 0 = Liftoff pass 1 (same chromosome), 1 = pass 2 (genome-wide)

Inputs : browser_build/surface/*.json, regions/, genevar/, gene_status.json, chunks/*/chrom_ids.tsv,
         chunks/surface/chrN.fa.fai
usage  : python3 browser_build/build_site_data.py [output_folder]     (default: site_build)
         The output folder gets a data/ subfolder. Copy it over site/data once checked.
"""
import bisect, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (CAVES, CHROMS, CHUNKS, GENEVAR, REGIONS, ROOT, STATUS, SURFACE,
                    chrom_ids, dump_json, load_json, pack)

PER_SHARD = 120
INDEX_FIELDS = ['id', 'sym', 'desc', 'chr', 's', 'e', 'str', 'shard', 'exon_bp',
                't_exon_diffs', 't_exon_cov%', 'm_exon_diffs', 'm_exon_cov%',
                't_status', 'm_status', 't_loc', 'm_loc',
                'p_exon_diffs', 'p_exon_cov%', 'p_status', 'p_loc']
KIND = {'protein_coding': 0, 'lncRNA': 1, 'pseudogene': 2, 'transcribed_pseudogene': 2,
        'snRNA': 3, 'snoRNA': 3, 'misc_RNA': 3, 'ncRNA': 3, 'tRNA': 4, 'rRNA': 4,
        'V_segment': 5, 'C_region': 5}

out_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'site_build')
data = os.path.join(out_dir, 'data')
os.makedirs(data, exist_ok=True)

genes = load_json(os.path.join(SURFACE, 'genes.json'))
models = load_json(os.path.join(SURFACE, 'models.json'))
status = load_json(STATUS)


def write(name, obj):
    dump_json(pack(obj), os.path.join(data, name))


KB = [k for _, k in CAVES]


def _union(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def pool_shard(shard):
    """Per-gene shard {gid: {tx, segs, v}} -> pooled form (see the module docstring)."""
    base = {}
    for g in shard.values():
        for a, b, q in g['segs']:
            for i, ch in enumerate(q):
                base[a + i] = ch
    pool = [[a, b, ''.join(base[p] for p in range(a, b + 1))] for a, b in _union(
        [x[:2] for g in shard.values() for x in g['segs']])]
    gaps = {k: _union([x for g in shard.values() for x in g['v'][k]['gaps']]) for k in KB}
    allv = {}
    for bit, k in enumerate(KB):
        for g in shard.values():
            for e in g['v'][k]['var']:
                t = tuple(e)
                allv[t] = allv.get(t, 0) | (1 << bit)
    var, last = [], 0
    for (pos, kind, ref, alt) in sorted(allv):
        e = [pos - last, kind, len(ref) if kind == 'D' else alt, allv[(pos, kind, ref, alt)]]
        n = len(ref)
        surf = ''.join(base.get(pos + i, '') for i in range(n)).upper()
        if kind != 'I' and surf != ref:
            e.append(ref)
        elif kind == 'I' and ref:
            e.append(ref)
        var.append(e)
        last = pos
    genes = {gid: {'tx': g['tx'], 'iv': [x[:2] for x in g['segs']]} for gid, g in shard.items()}
    return {'pool': pool, 'gaps': gaps, 'var': var, 'genes': genes}


def unpool(P):
    """Pooled form -> per-gene shard (mirror of expandShard in site/index.html)."""
    base = {}
    for a, b, q in P['pool']:
        for i, ch in enumerate(q):
            base[a + i] = ch
    ev, pos = [], 0
    for e in P['var']:
        pos += e[0]
        kind = e[1]
        if len(e) > 4:
            ref = e[4]
        elif kind == 'I':
            ref = ''
        else:
            n = e[2] if kind == 'D' else 1
            ref = ''.join(base[pos + i] for i in range(n)).upper()
        ev.append((pos, kind, ref, '' if kind == 'D' else e[2], e[3]))
    per = {}
    for bit, k in enumerate(KB):
        lst = [list(e[:4]) for e in ev if e[4] >> bit & 1]
        gl = P['gaps'][k]
        per[k] = (lst, [e[0] for e in lst], gl, [y for _, y in gl])
    out = {}
    for gid, g in P['genes'].items():
        segs = [[a, b, ''.join(base[p] for p in range(a, b + 1))] for a, b in g['iv']]
        v = {}
        for k in KB:
            lst, lpos, gl, gend = per[k]
            gp, vr = [], []
            for a, b in g['iv']:
                i = bisect.bisect_left(gend, a)
                while i < len(gl) and gl[i][0] <= b:
                    gp.append([max(a, gl[i][0]), min(b, gl[i][1])])
                    i += 1
                vr.extend(lst[bisect.bisect_left(lpos, a):bisect.bisect_right(lpos, b)])
            v[k] = {'gaps': gp, 'var': vr}
        out[gid] = {'tx': g['tx'], 'segs': segs, 'v': v}
    return out


# ---- gene shards + index ----
index = []
nshard = 0
for c in CHROMS:
    reg = load_json(os.path.join(REGIONS, f'chr{c}.json'))
    var = load_json(os.path.join(GENEVAR, f'chr{c}.json'))
    gl = [g for g in genes if g['chr'] == c and g['id'] in reg]
    for i in range(0, len(gl), PER_SHARD):
        sid = f'chr{c}_{i // PER_SHARD}'
        shard = {}
        for g in gl[i:i + PER_SHARD]:
            gid = g['id']
            txs = [t for t in models.get(gid, []) if t['type'] == 'mRNA'] or models.get(gid, [])
            v = var[gid]
            shard[gid] = {'tx': txs, 'segs': reg[gid], 'v': v}

            # summary: differences inside exons, and % of exon bases covered by the alignment
            ex = sorted({(a, b) for t in txs for a, b in t['ex']})
            exbp = sum(b - a + 1 for a, b in ex)
            inex = lambda pos: any(a <= pos <= b for a, b in ex)
            st = {}
            for _, k in CAVES:
                unc = sum(max(0, min(b, y) - max(a, x) + 1) for a, b in ex for x, y in v[k]['gaps'])
                st[k] = [sum(1 for e in v[k]['var'] if inex(e[0])),
                         round(100 * (1 - unc / exbp), 1) if exbp else 0]
            s = {k: status[cave][gid] for cave, k in CAVES}
            loc = {k: (s[k][1:4] if len(s[k]) > 1 else None) for k in s}
            index.append([gid, g['sym'], g['desc'], int(c), g['s'], g['e'], g['str'], sid, exbp,
                          *st['t'], *st['m'], s['t'][0], s['m'][0], loc['t'], loc['m'],
                          *st['p'], s['p'][0], loc['p']])
        pooled = pool_shard(shard)
        assert unpool(pooled) == shard, f'pooling changed {sid}'
        write(f'{sid}.json', pooled)
        nshard += 1
    print(f'chr{c}: {len(gl)} genes', flush=True)
write('index.json', index)

# ---- genomic context ----
chrlen = {}
for c in CHROMS:
    with open(os.path.join(CHUNKS, 'surface', f'chr{c}.fa.fai')) as f:
        chrlen[c] = int(f.readline().split('\t')[1])
ctx = [[g['id'], g['sym'], int(g['chr']), g['s'], g['e'], 1 if g['str'] == '+' else -1, KIND.get(g['bt'], 3)]
       for g in genes if g['chr'] in chrlen]
write('context.json', {'chrlen': chrlen, 'genes': ctx})

# ---- where each gene sits in each cave genome ----
caveloc = {}
for cave, k in CAVES:
    ids = chrom_ids(cave)
    caveloc[k] = {gid: [int(ids[s[1]]) if s[1] in ids else s[1], s[2], s[3], s[4], 0 if s[5] == 1 else 1]
                  for gid, s in status[cave].items() if len(s) > 1}
write('caveloc.json', caveloc)

print(f'{nshard} shards, {len(index)} genes in index, {len(ctx)} genes in context -> {data}')
