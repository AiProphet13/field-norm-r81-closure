"""step3_controls.py : validate the (record, variant) -> branch map on the planted controls.
For every control record that lift81q2 ran (ctl_truth_variants.csv) the map applied to the control's OWN branch must give exactly the variant
lift81q2 reports HIT_81.  The own branch is derived from ctl_meta.json (c1,c2 of the planted gates, exact slice labels from the control's u3),
with the overall sign fixed by matching the nine slice labels; no use of the ledger."""
import sys, csv, json, time
import numpy as np
from collections import Counter, defaultdict
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ledger_core import *
import rec_transform as RT

CTLCSV = PROJ / 'work' / 'run81' / 'ctl_truth_variants.csv'
LIFT = PROJ / 'work' / 'run81' / 'lift81_all.csv'
CTLDIR = RT.SRC / 'ctl'
banks, TRUTH = load_banks()
vsets = {b: Design(B['Y']) for b, B in banks.items()}
br = {}; t2b = {}
for bid, B in banks.items():
    groups, red = enum_branches(B['Y'])
    for key, tups in groups.items():
        tups = sorted(tups)
        for t in tups: t2b[(bid, t)] = '%s|%s' % (bid, tstr(tups[0]))
meta = {m['ctl']: m for m in json.load(open(CTLDIR / 'ctl_meta.json'))}
z = np.load(CTLDIR / 'records.npz'); V = z['V'].astype(np.int16); KEY = z['KEY']; recs = [r.split() for r in z['recs']]
orb = json.load(open(CTLDIR / 'orbits.json')); o_of_key = {k: i for i, k in enumerate(orb['orbit_keys'])}
# lift81 ctl statuses
lift = defaultdict(dict)
with open(LIFT, newline='') as f:
    for r in csv.DictReader(f):
        if r['set'] == 'ctl': lift[int(r['rec'])][int(r['vi'])] = r['status81']
# own branch of every control
own = {}
for k, m in meta.items():
    bid = m['bank']; Y = banks[bid]['Y']; c = (m['c1'], m['c2'])
    L00 = tuple(m['L_by_slice']['00']); cands = []
    for sc in (1, 2):
        t = norm_tuple(list(L00) + [(sc * c[0]) % 3, (sc * c[1]) % 3])
        ok = True
        for s in SLICES:
            try:
                li, sg = label_at(Y, t, s)
            except AssertionError: ok = False; break
            if FORMS36[li] != tuple(m['L_by_slice']['%d%d' % s]): ok = False; break
        if ok: cands.append(t)
    cands = sorted(set(cands))
    assert len(cands) == 1, (k, cands)
    own[k] = (bid, cands[0], t2b[(bid, cands[0])] if any(cands[0][2:4]) or True else None)
n_nonplain = sum(1 for k, v in own.items() if v[1][4] or v[1][5])
print('controls', len(meta), 'own branches derived; non-plain', n_nonplain, flush=True)

rows = list(csv.DictReader(open(CTLCSV, newline='')))
res = dict(records=0, match=0, mismatch=[], no_own_variant=[], frame_bad=0, nonplain_records=0, plain_records=0, hit_dist=Counter(), by_variant=Counter())
# frames
byorb = defaultdict(list)
for r in rows: byorb[o_of_key[int(KEY[int(r['rec'])])]].append(r)
for o, rs in sorted(byorb.items()):
    rep = orb['rep_record'][o]
    ref24 = V[rep][RT.C.HI]; tab = RT.C.ref_tables(ref24)
    grp = RT.read_group('ctl', 'o%d' % o)
    for r in rs:
        rec = int(r['rec']); p = recs[rec]
        k = int(p[0][3:]); bid = p[1]; s = (int(p[2]), int(p[3])); li = int(p[4]); t2 = int(p[5])
        assert meta[k]['bank'] == bid and int(r['ctl_id']) == k and r['bank'] == bid and r['t2'] == str(t2) and r['slice'] == '%d%d' % s
        m = RT.match(V[rec], ref24, tab)
        face_f, truth_f = grp['r%d' % rec]
        if face_f != m['face'] or truth_f != m['vi'].tolist(): res['frame_bad'] += 1; continue
        vb = variant_branches(banks[bid]['Y'], vsets[bid], s, t2, [FORMS36[li]], m['A3'])[0]
        ids = [t2b[(bid, tuple(int(c) for c in t))] for t in vb]
        ownid = own[k][2]
        vis = [i for i, x in enumerate(ids) if x == ownid]
        res['records'] += 1
        if any(own[k][1][4:]): res['nonplain_records'] += 1
        else: res['plain_records'] += 1
        hits = [int(x) for x in r['vi_hit'].split()] if r['vi_hit'] else []
        res['hit_dist'][len(hits)] += 1
        if len(vis) != 1: res['no_own_variant'].append([rec, k, vis]); continue
        res['by_variant'][vis[0]] += 1
        lst = lift[rec].get(vis[0])
        if hits == [vis[0]] or (vis[0] in hits and len(hits) > 1):
            res['match'] += 1
            assert lst == 'HIT_81', (rec, vis, lst)
        else: res['mismatch'].append([rec, k, own[k][1], vis[0], hits, lst])
res['hit_dist'] = dict(res['hit_dist']); res['by_variant'] = dict(res['by_variant'])
res['mismatch_n'] = len(res['mismatch']); res['mismatch'] = res['mismatch'][:20]
res['own_variant_status_HIT81_all'] = res['match'] == res['records']
json.dump(res, open(HERE / 'out' / 'step3_controls.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'mismatch'}))
print('mismatch sample', res['mismatch'][:5])
