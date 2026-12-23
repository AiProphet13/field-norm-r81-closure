"""evalctl.py DIR : every planted control record must be NONTIGHT or H36_HIT (never EXCL_*)."""
import sys, json, glob, numpy as np
from pathlib import Path
D = Path(sys.argv[1])
z = np.load(D / 'records.npz'); KEY = z['KEY']; recs = [r.split() for r in z['recs']]
orb = json.load(open(D / 'orbits.json')); meta = json.load(open(D / 'ctl_meta.json'))
cls = {}
for l in (D / 'cls_out.txt').read_text().split('\n'):
    p = l.split()
    if len(p) >= 4: cls[p[0]] = int(p[1].split('=')[1])
key2o = {k: 'o%d' % i for i, k in enumerate(orb['orbit_keys'])}
st = {}
for lg in glob.glob(str(D / 'fg' / 'o*' / 'face.log')):
    for l in Path(lg).read_text().split('\n'):
        p = l.split()
        if len(p) >= 2 and p[0] in ('EXCLUDED', 'H36_HIT'): st[int(p[1][1:])] = p[0]
bad = []; n = {'NONTIGHT': 0, 'H36_HIT': 0, 'EXCL_H36': 0, 'EXCL_S24': 0}
per = []
for m in meta:
    s = []
    for ri in m['records']:
        c = cls[key2o[int(KEY[ri])]]
        v = 'NONTIGHT' if c == 3 else ('EXCL_S24' if c == 5 else ('H36_HIT' if st.get(ri) == 'H36_HIT' else 'EXCL_H36'))
        n[v] += 1; s.append(v)
        if v.startswith('EXCL'): bad.append((m['ctl'], recs[ri], v))
    per.append((m['ctl'], m['bank'], sum(x == 'H36_HIT' for x in s), sum(x == 'NONTIGHT' for x in s)))
print('controls', len(meta), 'records', sum(n.values()), n)
print('controls with >=1 tight H36_HIT record', sum(1 for p in per if p[2] > 0), 'relabel formula ok', sum(m['relabel_formula_ok'] for m in meta), '/', len(meta))
print('excluded control records:', bad[:20])
json.dump(dict(counts=n, excluded=bad, per_control=per), open(D / 'ctl_result.json', 'w'))
