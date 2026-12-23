"""build_ledger.py : steps 1,2,4,5,6 of the ledger task.  usage: python -I -B -X utf8 build_ledger.py [OUTJSON]
Reads: work/indep/out/variants.csv, work/run81/lift81_all.csv, shared/tight_slices.json, model_input.json, scratch group files (frame check).
Writes: shared/final_ledger.json, shared/final_ledger_summary.md, work/ledger/out/record_map.csv"""
import sys, csv, json, time, itertools
from collections import defaultdict, Counter
import numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ledger_core import *
import rec_transform as RT

VARCSV = PROJ / 'work' / 'indep' / 'out' / 'variants.csv'
LIFT = PROJ / 'work' / 'run81' / 'lift81_all.csv'
TIGHT = PROJ / 'shared' / 'tight_slices.json'
OUTJ = Path(sys.argv[1]) if len(sys.argv) > 1 else PROJ / 'shared' / 'final_ledger.json'
t00 = time.time()
banks, TRUTH = load_banks()
# the chart must be the pipeline's chart
for bid, B in banks.items():
    assert np.array_equal(inv3(B['M']), RT.BANKI[bid] % 3), bid

# ---------------- step 1: branches
BR = {}; T2B = {}; INFO = {}
for bid, B in banks.items():
    groups, red = enum_branches(B['Y'])
    lst = []
    for key, tups in groups.items():
        tups = sorted(tups); rep = tups[0]
        dep = all(t[2] == 0 and t[3] == 0 for t in tups); plain = all(t[4] == 0 and t[5] == 0 for t in tups)
        typ = ('dep' if dep else 'indep') + '_' + ('plain' if plain else 'nonplain')
        bid_ = '%s|%s' % (bid, tstr(rep))
        lst.append(dict(id=bid_, rep=rep, tuples=tups, type=typ))
        for t in tups: T2B[(bid, t)] = bid_
        INFO[bid_] = lst[-1]; INFO[bid_]['bank'] = bid
    lst.sort(key=lambda b: b['rep']); BR[bid] = lst
    c = Counter(b['type'] for b in lst)
    assert dict(c) == dict(indep_plain=36, dep_plain=1, indep_nonplain=288, dep_nonplain=15), (bid, c)
print('step1 ok', round(time.time() - t00, 1), flush=True)

# ---------------- evidence
rows = []
with open(VARCSV, newline='') as f:
    for ln, r in enumerate(csv.DictReader(f), 2):
        r = dict(r); r['rec'] = int(r['rec']); r['t0'] = int(r['t0']); r['t1'] = int(r['t1']); r['Lidx'] = int(r['Lidx']); r['t2'] = int(r['t2']); r['line'] = ln
        rows.append(r)
assert [r['rec'] for r in rows] == list(range(len(rows))) and len(rows) == 7776
RIDX = {(r['bank'], r['t0'], r['t1'], r['Lidx'], r['t2']): r for r in rows}
assert len(RIDX) == 7776
lift = defaultdict(dict); liftline = {}
with open(LIFT, newline='') as f:
    for ln, r in enumerate(csv.DictReader(f), 2):
        if r['set'] != 'real': continue
        rec = int(r['rec']); vi = int(r['vi'])
        assert vi not in lift[rec], 'duplicate lift row'
        lift[rec][vi] = r['status81']; liftline[(rec, vi)] = ln
tight = json.loads(TIGHT.read_text())['banks']

# ---------------- step 2 (per record): transform of every H36_HIT record, variant -> branch
hit = [r for r in rows if r['status'] == 'H36_HIT']
orb_members = defaultdict(list)
for r in rows: orb_members[r['orbit']].append(r['rec'])
vsets = {bid: Design(B['Y']) for bid, B in banks.items()}
recmap = {}; frame_bad = 0; groupcache = {}
byorb = defaultdict(list)
for r in hit: byorb[r['orbit']].append(r)
for o, rs in sorted(byorb.items(), key=lambda kv: int(kv[0][1:])):
    rep = rows[min(orb_members[o])]
    v81rep = RT.v81_of_row(rep['bank'], rep['t0'], rep['t1'], rep['Lidx'], rep['t2'])
    ref24 = v81rep[RT.C.HI]; tab = RT.C.ref_tables(ref24)
    grp = RT.read_group('real', o)
    for r in rs:
        v81 = RT.v81_of_row(r['bank'], r['t0'], r['t1'], r['Lidx'], r['t2'])
        m = RT.match(v81, ref24, tab)
        face_f, truth_f = grp['r%d' % r['rec']]
        if face_f != m['face'] or truth_f != m['vi'].tolist(): frame_bad += 1
        vb = variant_branches(banks[r['bank']]['Y'], vsets[r['bank']], (r['t0'], r['t1']), r['t2'], [FORMS36[r['Lidx']]], m['A3'])[0]
        ids = [T2B[(r['bank'], tuple(int(c) for c in t))] for t in vb]
        frames = []
        for A3 in RT.all_frames(v81, m['vi'], m['face']):
            vbf = variant_branches(banks[r['bank']]['Y'], vsets[r['bank']], (r['t0'], r['t1']), r['t2'], [FORMS36[r['Lidx']]], A3)[0]
            frames.append([T2B[(r['bank'], tuple(int(c) for c in t))] for t in vbf])
        assert ids in frames, 'pipeline frame not among the matching frames'
        recmap[r['rec']] = dict(fc=m['fc'], A3=m['A3'].tolist(), sg=int(m['sg']), variant_branch=ids, frames=frames)
print('step2 per-record map: records', len(recmap), 'frame mismatches vs lift81 input files', frame_bad, round(time.time() - t00, 1), flush=True)
assert frame_bad == 0
with open(HERE / 'out' / 'record_map.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['rec', 'bank', 't0', 't1', 'Lidx', 't2', 'orbit', 'fc', 'A3', 'sign', 'branch_vi0', 'branch_vi1', 'branch_vi2', 'branch_vi3', 'branch_vi4', 'branch_vi5', 'branch_vi6', 'branch_vi7', 'branch_vi8'])
    for rec in sorted(recmap):
        r = rows[rec]; m = recmap[rec]
        w.writerow([rec, r['bank'], r['t0'], r['t1'], r['Lidx'], r['t2'], r['orbit'], m['fc'], ''.join(str(x) for row in m['A3'] for x in row), m['sg']] + [i.split('|')[1] for i in m['variant_branch']])

# ---------------- step 4: certificates of the independent non-plain branches
def slice_str(s): return '%d%d' % s
EX = ('EXCL_H36', 'EXCL_S24')
ledger_b = {}
for bid, B in banks.items():
    Y = B['Y']
    for b in BR[bid]:
        if b['type'] != 'indep_nonplain': continue
        certs = []; tried = []
        for s in SLICES:
            li, sgn = label_at(Y, b['rep'], s)
            for t2 in range(3):
                r = RIDX[(bid, s[0], s[1], li, t2)]
                st = r['status']
                if st in EX:
                    certs.append(['H', slice_str(s), t2, r['rec'], st, 'variants.csv:%d %s' % (r['line'], r['evidence'])])
                    tried.append([slice_str(s), t2, r['rec'], st])
                elif st == 'H36_HIT':
                    vis = sorted({i for fr in recmap[r['rec']]['frames'] for i, x in enumerate(fr) if x == b['id']})
                    assert vis and all(sum(1 for x in fr if x == b['id']) == 1 for fr in recmap[r['rec']]['frames'] if b['id'] in fr), (b['id'], s, t2, vis)
                    for vi in vis:
                        s81 = lift[r['rec']].get(vi, 'MISSING')
                        tried.append([slice_str(s), t2, r['rec'], st, vi, s81])
                        if s81 == 'EXCLUDED_81':
                            certs.append(['81', slice_str(s), t2, r['rec'], vi, s81, 'lift81_all.csv:%d (set=real rec=%d vi=%d) <- variants.csv:%d' % (liftline[(r['rec'], vi)], r['rec'], vi, r['line'])])
                else:
                    tried.append([slice_str(s), t2, r['rec'], st])
        canon = next((c for c in certs if c[0] == 'H'), None) or next((c for c in certs if c[0] == '81'), None)
        certs = [c if c is canon else c[:-1] for c in certs]      # evidence pointers kept for the canonical certificate only (file size); rec/status identify the rest
        ledger_b[b['id']] = dict(bank=bid, type='indep_nonplain', a=''.join(map(str, b['rep'][:4])), c1=b['rep'][4], c2=b['rep'][5], tuples=[tstr(t) for t in b['tuples']],
                                 canonical=canon, certs=certs, n_certs=len(certs), n_H=sum(1 for c in certs if c[0] == 'H'), n_81=sum(1 for c in certs if c[0] == '81'),
                                 status='CLOSED' if certs else 'OPEN', tried=None if certs else tried)

# ---------------- step 5: dependent non-plain branches
for bid, B in banks.items():
    Y = B['Y']; aff = np.column_stack([np.ones(81, dtype=np.int64), Y]).T      # rows 1,y0..y3
    tl = set(tight[bid]['tight_slices'])
    for b in BR[bid]:
        if b['type'] != 'dep_nonplain': continue
        per = {}
        for s in SLICES:
            D = (Y[:, 0] != s[0]) & (Y[:, 1] != s[1])
            res = []
            for t in b['tuples']:
                u = u_of(Y, t); u2 = (u * u) % 3
                res.append(rank3(np.vstack([aff[:, D], u2[D][None, :]])) == rank3(aff[:, D]))
            assert len(set(res)) == 1, 'tuples of one space disagree on affine-on-D'
            per[slice_str(s)] = res[0]
        affs = [k for k, v in per.items() if v]
        certs = [['D', k, 'rank_ok+tight', 'tight_slices.json:%s@%s' % (bid, k)] for k in affs if k in tl]
        ledger_b[b['id']] = dict(bank=bid, type='dep_nonplain', a=''.join(map(str, b['rep'][:4])), c1=b['rep'][4], c2=b['rep'][5], tuples=[tstr(t) for t in b['tuples']],
                                 canonical=certs[0] if certs else None, certs=certs, n_certs=len(certs), n_H=0, n_81=0,
                                 affine_slices=affs, tight_slices_of_bank=sorted(tl), status='CLOSED' if certs else 'OPEN', tried=None if certs else dict(affine_slices=affs, tight=sorted(tl)))
for bid in banks:
    for b in BR[bid]:
        if b['type'].endswith('_plain'):
            ledger_b[b['id']] = dict(bank=bid, type=b['type'], a=''.join(map(str, b['rep'][:4])), c1=b['rep'][4], c2=b['rep'][5], tuples=[tstr(t) for t in b['tuples']],
                                     canonical=None, certs=[], n_certs=0, n_H=0, n_81=0, status='PLAIN_Q3_OUT_OF_SCOPE', tried=None)

# ---------------- verdicts
per_bank = {}
for bid in banks:
    bs = [v for k, v in ledger_b.items() if v['bank'] == bid]
    c = Counter(v['type'] for v in bs)
    ind = [v for v in bs if v['type'] == 'indep_nonplain']; dep = [v for v in bs if v['type'] == 'dep_nonplain']
    opn = [k for k, v in ledger_b.items() if v['bank'] == bid and v['type'] in ('indep_nonplain', 'dep_nonplain') and v['status'] == 'OPEN']
    per_bank[bid] = dict(counts=dict(c), total_branches=len(bs),
                         indep_nonplain=dict(n=len(ind), with_H=sum(1 for v in ind if v['n_H']), only_81=sum(1 for v in ind if not v['n_H'] and v['n_81']), none=sum(1 for v in ind if not v['n_certs']),
                                             canonical_H=sum(1 for v in ind if v['canonical'] and v['canonical'][0] == 'H'), canonical_81=sum(1 for v in ind if v['canonical'] and v['canonical'][0] == '81')),
                         dep_nonplain=dict(n=len(dep), closed_by_tightness=sum(1 for v in dep if v['n_certs'])),
                         open=opn, n_open=len(opn), verdict='CLOSED' if not opn and len(ind) == 288 and len(dep) == 15 else 'OPEN')
led = dict(meta=dict(builder='work/ledger/build_ledger.py', date='2026-12-22', evidence=dict(variants_csv=str(VARCSV), lift81_all_csv=str(LIFT), tight_slices=str(TIGHT)),
                     rule='bank CLOSED iff all 288 independent + 15 dependent non-plain branches have a certificate; plain branches (36+1 per bank) are q3 circuits, not part of q2',
                     cert_formats=dict(H='[H, slice, t2, rec, status, pointer]', c81='[81, slice, t2, rec, vi, status81, pointer]', D='[D, slice, rank_ok+tight, pointer]'),
                     branch_id='bank|a0a1a2a3c1c2 (sign-normalised canonical representative); tuples = all sign-normalised tuples of the same V3 space', frame_mismatches=frame_bad,
                     computer_assisted_no_lean=True),
           banks=per_bank, branches=ledger_b)
OUTJ.write_text(json.dumps(led, separators=(',', ':')), encoding='utf-8', newline='\n')
print('ledger bytes', OUTJ.stat().st_size, round(time.time() - t00, 1))
for bid, v in per_bank.items(): print(bid, v['verdict'], 'indep', v['indep_nonplain'], 'dep', v['dep_nonplain'], 'open', v['n_open'])
tot_open = sum(v['n_open'] for v in per_bank.values())
print('TOTAL non-plain branches', sum(v['indep_nonplain']['n'] + v['dep_nonplain']['n'] for v in per_bank.values()), 'open', tot_open)
