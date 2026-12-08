"""Per-gene cave-vs-surface differences from the minimap2 asm5 alignments (cs tags).

For each surface protein-coding gene region (browser_build/regions/chrN.json) and each cave genome:
  gaps: surface intervals inside the regions NOT covered by any cave alignment ("unverified")
  var : [pos, kind, ref, alt]   kind S = substitution,
                                     D = deletion in cave (ref = deleted surface bases),
                                     I = insertion in cave (inserted after surface position pos)
Alignments with MAPQ < 5 are skipped. Where alignments overlap, the best one
(highest MAPQ, then longest) wins each surface base.

Inputs : browser_build/regions/chrN.json, align/<cave>/chrN.paf.gz
Output : browser_build/genevar/chrN.json  {gene_id: {"t": {...}, "m": {...}, "p": {...}}}
usage  : python3 browser_build/call_variants.py [chrN ...]     (default: all 25; finished ones are skipped,
                                                                add --force to redo them)
"""
import bisect, gzip, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ALIGN, CAVES, CHROMS, GENEVAR, REGIONS, load_json, dump_json

TOK = re.compile(r'(:\d+|\*[a-z][a-z]|[+\-][a-z]+|~[a-z]{2}\d+[a-z]{2})')
MIN_MAPQ = 5

force = '--force' in sys.argv
wanted = [a for a in sys.argv[1:] if a != '--force'] or [f'chr{n}' for n in CHROMS]
os.makedirs(GENEVAR, exist_ok=True)


def cave_events(paf):
    """Surface-coverage mask and sorted difference list for one cave chromosome."""
    alns = []
    with gzip.open(paf, 'rt') as f:
        for l in f:
            p = l.rstrip('\n').split('\t')
            cs = next((x[5:] for x in p[12:] if x.startswith('cs:Z:')), None)
            if cs is None or int(p[11]) < MIN_MAPQ:
                continue
            alns.append((int(p[11]), int(p[8]) - int(p[7]), int(p[7]), int(p[8]), cs))
    alns.sort(key=lambda a: (-a[0], -a[1]))
    L = max((a[3] for a in alns), default=0) + 1
    mask = bytearray(L + 2)
    ev = []
    for _, _, ts, te, cs in alns:
        pos = ts  # 0-based surface position of the next base
        for t in TOK.findall(cs):
            ch = t[0]
            if ch == ':':
                pos += int(t[1:])
            elif ch == '*':
                if not mask[pos]:
                    ev.append((pos + 1, 'S', t[1].upper(), t[2].upper()))
                pos += 1
            elif ch == '-':
                if not mask[pos]:
                    ev.append((pos + 1, 'D', t[1:].upper(), ''))
                pos += len(t) - 1
            elif ch == '+':
                if pos == 0 or not mask[pos - 1]:
                    ev.append((pos, 'I', '', t[1:].upper()))
        mask[ts:te] = b'\x01' * (te - ts)
    ev.sort()
    return mask, ev, [e[0] for e in ev]


summary = {}
for c in wanted:
    out_path = os.path.join(GENEVAR, f'{c}.json')
    if os.path.exists(out_path) and not force:
        print(c, 'already done, skipping', flush=True)
        continue
    regions = load_json(os.path.join(REGIONS, f'{c}.json'))
    res = {g: {} for g in regions}
    for cave, k in CAVES:
        mask, ev, ev_pos = cave_events(os.path.join(ALIGN, cave, f'{c}.paf.gz'))
        n_mask = len(mask)
        s = summary.setdefault(k, [0, 0, 0])
        for g, segs in regions.items():
            gaps, var = [], []
            for a, b, _ in segs:
                i = a
                while i <= b:  # uncovered runs inside [a, b] (1-based)
                    if i - 1 >= n_mask or not mask[i - 1]:
                        j = i
                        while j <= b and (j - 1 >= n_mask or not mask[j - 1]):
                            j += 1
                        gaps.append([i, j - 1])
                        i = j
                    else:
                        z = mask.find(b'\x00', i - 1, b)
                        i = b + 1 if z == -1 else z + 1
                lo = bisect.bisect_left(ev_pos, a)
                hi = bisect.bisect_right(ev_pos, b)
                var.extend(list(e) for e in ev[lo:hi])
                s[0] += b - a + 1
            s[1] += sum(y - x + 1 for x, y in gaps)
            s[2] += len(var)
            res[g][k] = {'gaps': gaps, 'var': var}
        del mask, ev, ev_pos
    tmp = out_path + '.part'
    dump_json(res, tmp)
    os.replace(tmp, out_path)
    print(c, {k: (round(100 * (1 - v[1] / v[0]), 1), v[2]) for k, v in summary.items()}, flush=True)

for k, (tot, unc, nv) in summary.items():
    print(f'{k}: region bp {tot}, covered {100 * (1 - unc / tot):.1f}%, '
          f'differences {nv} ({1000 * nv / max(1, tot - unc):.2f} per kb covered)')
