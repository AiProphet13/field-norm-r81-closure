"""assemble.py DIR OUTDIR : variant table + case verdicts (pack slice labels, plus multi-slice relabel coverage)."""
import sys, json, glob, os, itertools, csv
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *

D = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
SHARED = Path('C:/LAB/CLOSURE/shared')
z = np.load(D / 'records.npz'); recs = [r.split() for r in z['recs']]; KEY = z['KEY']
orb = json.load(open(D / 'orbits.json'))
cls = {}
clsline = {}
for ln, l in enumerate((D / 'cls_out.txt').read_text().split('\n'), 1):
    p = l.split()
    if len(p) >= 4: cls[p[0]] = int(p[1].split('=')[1]); clsline[p[0]] = ln
key2orb = {k: 'o%d' % i for i, k in enumerate(orb['orbit_keys'])}
status = {}; evid = {}
for lg in sorted(glob.glob(str(D / 'fg' / 'o*' / 'face.log'))):
    o = Path(lg).parent.name
    for ln, l in enumerate(Path(lg).read_text().split('\n'), 1):
        p = l.split()
        if len(p) >= 2 and p[0] in ('EXCLUDED', 'H36_HIT'):
            status[int(p[1][1:])] = 'EXCL_H36' if p[0] == 'EXCLUDED' else 'H36_HIT'
            evid[int(p[1][1:])] = '%s/face.log:%d' % (o, ln)
var = []
for i, (b, s0, s1, li, t2) in enumerate(recs):
    o = key2orb[int(KEY[i])]; c = cls[o]
    if c == 3: st = 'NONTIGHT'; ev = 'cls_out.txt:%d' % clsline[o]
    elif c == 5: st = 'EXCL_S24'; ev = 'cls_out.txt:%d' % clsline[o]
    else: st = status[i]; ev = evid[i]
    var.append(dict(i=i, bank=b, st=(int(s0), int(s1)), L=int(li), t2=int(t2), orbit=o, cls=c, status=st, evidence=ev))
with open(OUT / 'variants.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['rec', 'bank', 't0', 't1', 'Lidx', 'L', 't2', 'orbit', 'class', 'status', 'evidence'])
    for v in var: w.writerow([v['i'], v['bank'], v['st'][0], v['st'][1], v['L'], ''.join(map(str, FORMS36[v['L']])), v['t2'], v['orbit'], v['cls'], v['status'], v['evidence']])
EX = ('EXCL_H36', 'EXCL_S24')
from collections import defaultdict
tab = defaultdict(list)
for v in var: tab[(v['bank'], v['st'], v['L'])].append(v)
LIDX = {l: i for i, l in enumerate(FORMS36)}


def norm(L):
    L = [x % 3 for x in L]
    f = next(x for x in L if x)
    if f == 2: L = [(-x) % 3 for x in L]
    return tuple(L)


def excl(bank, st, li): return any(v['status'] in EX for v in tab[(bank, st, li)])


cases = {}
cnt = defaultdict(int)
for r in BANKS:
    bid = r['id']; sp = pack_slice(bid)
    for li, L in enumerate(FORMS36):
        vs = tab[(bid, sp, li)]
        stat = ','.join('%d:%s' % (v['t2'], v['status']) for v in vs)
        ex = [v for v in vs if v['status'] in EX]
        tight = [v for v in vs if v['cls'] == 4]
        # multislice: circuit (ell', c1, c2): label at slice s = L + c1*(t0*-t0)*e0 + c2*(t1*-t1)*e1
        rem = []; viaslice = {}
        for c1 in range(3):
            for c2 in range(3):
                hit = None
                for s in SLICES:
                    L2 = list(L); L2[0] += c1 * (sp[0] - s[0]); L2[1] += c2 * (sp[1] - s[1])
                    li2 = LIDX[norm(L2)]
                    if excl(bid, s, li2): hit = [list(s), li2]; break
                if hit is None: rem.append([c1, c2])
                else: viaslice['%d%d' % (c1, c2)] = hit
        if ex:
            verdict = 'EXCLUDED_TERMINAL' if ex[0]['status'] == 'EXCL_S24' else 'EXCLUDED_H36'
            used = ex[0]
        elif not rem: verdict = 'EXCLUDED_MULTISLICE'; used = None
        elif tight: verdict = 'SURVIVOR'; used = None
        else: verdict = 'NO_TIGHT_VARIANT'; used = None
        cnt[verdict] += 1
        cases['%s-%s' % (bid, ''.join(map(str, L)))] = dict(
            bank=bid, slice=list(sp), L=list(L), verdict=verdict, pack_slice_variants=stat,
            variant_used=None if used is None else dict(t2=used['t2'], orbit=used['orbit'], status=used['status']),
            evidence=None if used is None else used['evidence'],
            n_unexcluded_circuit_classes_c1c2_after_all_slices=len(rem), unexcluded_c=rem,
            tight_variants=[v['t2'] for v in tight])
json.dump(dict(counts=dict(cnt), n_cases=len(cases), evidence_root='scratch q2build/indep/real/fg + copies under work/indep/evidence', cases=cases),
          open(SHARED / 'indep_cases.json', 'w'), indent=1)
print(dict(cnt))
# per-bank summary
for r in BANKS:
    bid = r['id']; c = defaultdict(int)
    for k, v in cases.items():
        if v['bank'] == bid: c[v['verdict']] += 1
    print(bid, dict(c))
# slice-level stats
sc = defaultdict(lambda: defaultdict(int))
for (b, s, li), vs in tab.items():
    sc[b][str(s)] += any(v['status'] in EX for v in vs)
print({b: dict(x) for b, x in sc.items()})
sv = defaultdict(int)
for v in var: sv[v['status']] += 1
print(dict(sv))
