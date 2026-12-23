"""step12.py : step 1 (branch enumeration, counts) and step 2 (variant map bijection + slice-label formula), all banks.
Writes work/ledger/out/branches.json (per bank: groups) and out/step12_report.json."""
import sys, json, itertools, time
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ledger_core import *

OUT = Path(__file__).resolve().parent / 'out'; OUT.mkdir(exist_ok=True)
banks, TRUTH = load_banks()
t0 = time.time()
rep = {}; BR = {}
EXPECT = dict(plain_indep=36, plain_dep=1, indep_nonplain=288, dep_nonplain=15, total=340)
all_ok = True
for bid, B in banks.items():
    Y = B['Y']
    groups, red = enum_branches(Y)
    brs = []
    for key, tups in groups.items():
        tups = sorted(tups)
        dep = [t[2] == 0 and t[3] == 0 for t in tups]
        plain = [t[4] == 0 and t[5] == 0 for t in tups]
        brs.append(dict(rep=tups[0], tuples=tups, dependent=all(dep), mixed_dep=(any(dep) and not all(dep)),
                        plain=all(plain), mixed_plain=(any(plain) and not all(plain))))
    brs.sort(key=lambda b: b['rep'])
    cnt = dict(plain_indep=sum(1 for b in brs if not b['dependent'] and b['plain']),
               plain_dep=sum(1 for b in brs if b['dependent'] and b['plain']),
               indep_nonplain=sum(1 for b in brs if not b['dependent'] and not b['plain']),
               dep_nonplain=sum(1 for b in brs if b['dependent'] and not b['plain']), total=len(brs))
    tup_per = {}
    for b in brs: tup_per[len(b['tuples'])] = tup_per.get(len(b['tuples']), 0) + 1
    ok = cnt == EXPECT and not any(b['mixed_dep'] or b['mixed_plain'] for b in brs)
    all_ok &= ok
    rep[bid] = dict(counts=cnt, matches_arch=ok, redundant_tuples=len(red), n_tuples_total=364, tuples_per_space=tup_per,
                    redundant_list=[tstr(t) for t in red])
    BR[bid] = [dict(rep=tstr(b['rep']), tuples=[tstr(t) for t in b['tuples']], dependent=b['dependent'], plain=b['plain']) for b in brs]
    print(bid, cnt, 'ok' if ok else 'DIFF', 'redundant tuples', len(red), 'tuples/space', tup_per, round(time.time() - t0, 1), flush=True)
json.dump(BR, open(OUT / 'branches.json', 'w'))

# ---- step 2a: slice-label formula  L_s = norm(a - c1*s0*e0 - c2*s1*e1)  (numeric exact_L vs formula) over all branch tuples
fm_bad = 0; fm_n = 0
for bid, B in banks.items():
    Y = B['Y']
    for t in tuples364():
        u = u_of(Y, t)
        for s in SLICES:
            L = exact_L(Y, u, s)
            form = (t[0] - t[4] * s[0], t[1] - t[5] * s[1], t[2], t[3])
            fm_n += 1
            if tuple(x % 3 for x in L) != tuple(x % 3 for x in form): fm_bad += 1
rep['label_formula'] = dict(checked=fm_n, mismatches=fm_bad)
print('label formula', fm_n, 'mismatches', fm_bad, flush=True)

# ---- step 2b: bijection (36 labels x 9 variants) <-> 324 independent V2 spaces, for every bank, slice, t2 and EVERY signed permutation A3 (48)
tab = {}
for bid, B in banks.items():
    t2b = {}
    for b in BR[bid]:
        for t in b['tuples']: t2b[tuple(int(c) for c in t)] = tuple(int(c) for c in b['rep'])
    tab[bid] = t2b
bij = dict(checked=0, failed=0, details=[])
Lall = np.array(FORMS36, dtype=np.int64)
for bid, B in banks.items():
    Y = B['Y']; des = Design(Y)
    indep = {tuple(int(c) for c in b['rep']) for b in BR[bid] if not b['dependent']}
    assert len(indep) == 324
    for pr in itertools.permutations(range(3)):
        for sg in itertools.product((1, 2), repeat=3):
            A3 = signed_perm_A3(pr, sg)
            for s in SLICES:
                for t2 in range(3):
                    br = variant_branches(Y, des, s, t2, Lall, A3)             # (36,9,6)
                    ids = [tab[bid][tuple(int(c) for c in x)] for x in br.reshape(-1, 6)]
                    bij['checked'] += 1
                    if len(set(ids)) != 324 or set(ids) != indep:
                        bij['failed'] += 1
                        if len(bij['details']) < 10: bij['details'].append([bid, pr, sg, s, t2, len(set(ids))])
    print('bijection', bid, bij['checked'], 'failed', bij['failed'], round(time.time() - t0, 1), flush=True)
rep['bijection'] = bij
rep['all_ok'] = bool(all_ok and bij['failed'] == 0 and fm_bad == 0)
json.dump(rep, open(OUT / 'step12_report.json', 'w'), indent=1)
print('STEP12 all_ok', rep['all_ok'], 'sec', round(time.time() - t0, 1))
