"""audit_ledger.py : independent auditor of shared/final_ledger.json.
Re-derives, from RAW evidence only (variants.csv, lift81_all.csv, tight_slices.json, model_input.json, and the group files that lift81q2 actually read),
  - the branch set per bank (own elimination code, quotient-by-V1 residue key; no use of ledger_core.py / build_ledger.py),
  - every slice label (finite differences), every (record, variant) -> branch (frame found by exhaustive search over the 7776 transforms against the
    group file lift81q2 read; gate argument identified by brute force over all 729 tuples), every dependent affine-on-D_s test (brute force over 243 affine functions),
  - every certificate (H, 81, D) and the per-bank verdicts, then compares with the ledger (every ledger certificate must be re-derived; every derived one must be listed).
Shared with the pipeline (not with the builder): common.py (chart / build_v81 / transformation group) because lift81q2 inputs were made with it.
usage: python -I -B -X utf8 audit_ledger.py [--ledger F] [--variants F] [--lift F] [--tight F] [--selftest]"""
import sys, json, csv, itertools, random, time, pickle, os, copy
import numpy as np
from pathlib import Path
from collections import defaultdict, Counter

HERE = Path(__file__).resolve().parent
PROJ = Path('C:/LAB/CLOSURE')
MODEL = Path('C:/LAB/SCRATCH/q2paste/q3_work/model_input.json')
GROUPS = Path('C:/LAB/SCRATCH/q2build/indep/real/fg')
SCR = Path('C:/LAB/SCRATCH/q2build2/ledger')
DEF = dict(ledger=PROJ / 'shared' / 'final_ledger.json', variants=PROJ / 'work' / 'indep' / 'out' / 'variants.csv',
           lift=PROJ / 'work' / 'run81' / 'lift81_all.csv', tight=PROJ / 'shared' / 'tight_slices.json')
EX = ('EXCL_H36', 'EXCL_S24')
SL = ['%d%d' % (a, b) for a in range(3) for b in range(3)]
PTS = np.array(list(itertools.product(range(3), repeat=4)), dtype=np.int64)
FORMS36 = [v for v in itertools.product(range(3), repeat=4) if any(v[2:]) and next(x for x in v if x) == 1]
T729 = [t for t in itertools.product(range(3), repeat=6)]


# ---------- own F3 elimination (pivot list, insertion order)
def f3_reduce(v, basis):
    v = v.copy()
    for p, b in basis:
        if v[p]: v = (v - v[p] * b) % 3
    return v


def f3_basis(rows):
    basis = []
    for v in rows:
        r = f3_reduce(np.asarray(v, dtype=np.int64) % 3, basis)
        nz = np.flatnonzero(r)
        if len(nz):
            basis.append((int(nz[0]), (r * r[nz[0]]) % 3))      # 1*1=1, 2*2=1: multiplying by the pivot value normalises it
    return basis


def norm6(t):
    nz = [x for x in t if x % 3]
    return tuple(int(x) % 3 for x in t) if nz[0] % 3 == 1 else tuple((-int(x)) % 3 for x in t)


def own_charts(forms_by_bank):
    out = {}
    for bid, forms in forms_by_bank.items():
        for C in itertools.combinations(list(np.eye(4, dtype=np.int64)), 2):
            M = np.array(list(forms) + list(C), dtype=np.int64)
            if int(round(np.linalg.det(M))) % 3 != 0: break
        Y = (PTS @ M.T) % 3
        U = np.array([(Y @ np.array(t[:4]) + t[4] * Y[:, 0] ** 2 + t[5] * Y[:, 1] ** 2) % 3 for t in T729])     # (729,81)
        out[bid] = dict(M=M, Y=Y, U=U)
    return out


def own_branches(Y):
    base = [np.ones(81, dtype=np.int64)] + [Y[:, j] for j in range(4)] + [Y[:, 0] ** 2 % 3, Y[:, 1] ** 2 % 3]
    B1 = f3_basis(base); assert len(B1) == 7
    groups = {}
    for t in T729:
        if not any(t) or next(x for x in t if x) != 1: continue
        u = (Y @ np.array(t[:4]) + t[4] * Y[:, 0] ** 2 + t[5] * Y[:, 1] ** 2) % 3
        r = f3_reduce((u * u) % 3, B1)
        nz = np.flatnonzero(r)
        if not len(nz): continue
        r = (r * r[nz[0]]) % 3
        groups.setdefault(r.tobytes(), []).append(t)
    return groups


def own_label(Y, u, s):
    D = np.flatnonzero((Y[:, 0] != s[0]) & (Y[:, 1] != s[1]))
    pos = {tuple(int(c) for c in Y[i]): i for i in D}
    L = []
    for j in range(4):
        for i in D:
            y = [int(c) for c in Y[i]]; y[j] = (y[j] + 1) % 3
            k = pos.get(tuple(y))
            if k is not None: L.append(int((u[k] - u[i]) % 3)); break
    assert len(L) == 4
    assert len(set(((u[D] - Y[D] @ np.array(L)) % 3).tolist())) == 1, 'not affine on D_s'
    f = next(x for x in L if x)
    if f == 2: L = [(2 * x) % 3 for x in L]
    return FORMS36.index(tuple(L))


def affine_on_D(Y, u2, s):
    D = np.flatnonzero((Y[:, 0] != s[0]) & (Y[:, 1] != s[1]))
    target = u2[D]
    A = np.column_stack([np.ones(len(D), dtype=np.int64), Y[D]])
    for co in itertools.product(range(3), repeat=5):                # all 243 affine functions on D_s
        if np.array_equal((A @ np.array(co)) % 3, target): return True
    return False


# ---------- inputs
_cache = {}


def read_variants(p):
    key = ('v', str(p), os.path.getmtime(p))
    if key not in _cache:
        rows = []
        with open(p, newline='') as f:
            for r in csv.DictReader(f):
                rows.append(dict(rec=int(r['rec']), bank=r['bank'], t0=int(r['t0']), t1=int(r['t1']), Lidx=int(r['Lidx']), L=r['L'], t2=int(r['t2']), orbit=r['orbit'], cls=int(r['class']), status=r['status'], evidence=r['evidence']))
        _cache[key] = rows
    return _cache[key]


def read_lift(p):
    key = ('l', str(p), os.path.getmtime(p))
    if key not in _cache:
        d = {}
        with open(p, newline='') as f:
            for r in csv.DictReader(f):
                if r['set'] == 'real': d[(int(r['rec']), int(r['vi']))] = r['status81']
        _cache[key] = d
    return _cache[key]


# ---------- static part (independent of statuses): branches, labels, frames, affine tests
def build_static(vrows):
    t0 = time.time()
    d = json.loads(MODEL.read_text())
    forms = {r['id']: r['forms'] for r in d['banks'] if r['q'] == 2}; TRUTH = np.array(d['truth'], dtype=np.int64)
    ch = own_charts(forms)
    S = dict(branches={}, label={}, affine={}, tup2id={}, varmap={}, nframes=Counter(), banks=list(forms))
    for bid in forms:
        Y = ch[bid]['Y']
        for key, tups in own_branches(Y).items():
            tups = sorted(tups); rep = tups[0]; bidn = '%s|%s' % (bid, ''.join(map(str, rep)))
            dep = all(t[2] == 0 and t[3] == 0 for t in tups); plain = all(t[4] == 0 and t[5] == 0 for t in tups)
            typ = ('dep' if dep else 'indep') + '_' + ('plain' if plain else 'nonplain')
            S['branches'][bidn] = dict(bank=bid, rep=rep, tuples=tups, type=typ)
            for t in tups: S['tup2id'][(bid, t)] = bidn
            if typ == 'indep_nonplain':
                S['label'][bidn] = {sl: own_label(Y, (Y @ np.array(rep[:4]) + rep[4] * Y[:, 0] ** 2 + rep[5] * Y[:, 1] ** 2) % 3, (int(sl[0]), int(sl[1]))) for sl in SL}
            if typ == 'dep_nonplain':
                S['affine'][bidn] = {}
                for sl in SL:
                    res = set()
                    for t in tups:
                        u = (Y @ np.array(t[:4]) + t[4] * Y[:, 0] ** 2 + t[5] * Y[:, 1] ** 2) % 3
                        res.add(affine_on_D(Y, (u * u) % 3, (int(sl[0]), int(sl[1]))))
                    assert len(res) == 1
                    S['affine'][bidn][sl] = res.pop()
    print('static: branches', len(S['branches']), round(time.time() - t0, 1), flush=True)
    # frames: search every transform against the group file lift81q2 read
    sys.path.insert(0, str(PROJ / 'work' / 'indep'))
    import common as C
    ZI = np.array([((C.pts - b) @ C.inv(A).T % 3) @ C.ix for (A, b) in C.transformations])      # (7776,81)
    FCS = np.array([int(np.flatnonzero(A[:3, 2])[0]) for (A, b) in C.transformations])
    BI = {r['id']: C.bank_I(r) for r in C.BANKS}
    grpcache = {}
    nrec = 0
    for r in vrows:
        o = r['orbit']; gp = GROUPS / o / 'q3_pilot_group.txt'
        if r['cls'] != 4 or not gp.exists(): continue
        if o not in grpcache:
            lines = gp.read_text().split('\n'); n = int(lines[0]); g = {}
            for l in lines[1:1 + n]:
                p = l.split(); g[p[0]] = (int(p[1]), np.array([int(x) for x in p[2:]], dtype=np.int64))
            grpcache[o] = g
        face, R = grpcache[o]['r%d' % r['rec']]
        v81 = C.build_v81(C.TRUTH, BI[r['bank']], C.chart_J(FORMS36[r['Lidx']]), (r['t0'], r['t1']), r['t2']).astype(np.int64)
        G = v81[ZI]
        ok = ((G == R).all(axis=1)) | (((2 * G) % 3 == R).all(axis=1))
        ok &= (FCS == face.bit_length() - 1)
        gis = np.flatnonzero(ok)
        assert len(gis), ('no transform reproduces the lift81q2 input', r['rec'])
        a3s = {}
        for gi in gis:
            A3 = np.array(C.transformations[gi][0][:3, :3], dtype=np.int64); a3s[A3.tobytes()] = A3
        S['nframes'][len(a3s)] += 1
        Y = ch[r['bank']]['Y']; U = ch[r['bank']]['U']
        ys = Y - np.array([r['t0'], r['t1'], 0, 0])
        z = [ys[:, 0], ys[:, 1], (ys @ np.array(FORMS36[r['Lidx']]) - r['t2']) % 3]
        vm = [set() for _ in range(9)]
        for A3 in a3s.values():
            p = [sum(A3[j, k] * z[k] for k in range(3)) % 3 for j in range(3)]
            fc = int(np.flatnonzero(A3[:, 2])[0]); j0, j1 = [j for j in range(3) if j != fc]
            W = np.array([(p[fc] + (vi % 3) * (p[j0] ** 2 - 1) + (vi // 3) * (p[j1] ** 2 - 1)) % 3 for vi in range(9)])      # (9,81)
            diff = (W[:, None, :] - U[None, :, :]) % 3
            hit = (diff == diff[:, :, :1]).all(axis=2)                                                                         # (9,729)
            for vi in range(9):
                ts = np.flatnonzero(hit[vi]); assert len(ts) == 1, (r['rec'], vi, len(ts))
                vm[vi].add(S['tup2id'][(r['bank'], norm6(T729[ts[0]]))])
        S['varmap'][r['rec']] = [frozenset(x) for x in vm]
        nrec += 1
    print('static: frames for', nrec, 'records; distinct matching A3 per record', dict(S['nframes']), round(time.time() - t0, 1), flush=True)
    return S


def get_static(vrows):
    cp = SCR / 'audit_static.pkl'
    if cp.exists(): return pickle.load(open(cp, 'rb'))
    S = build_static(vrows); SCR.mkdir(exist_ok=True)
    pickle.dump(S, open(cp, 'wb'))
    return S


# ---------- the audit proper (cheap; reads statuses from the files it is given)
def audit(P, S, quiet=False):
    led = json.loads(Path(P['ledger']).read_text())
    rows = read_variants(P['variants']); lift = read_lift(P['lift']); tight = json.loads(Path(P['tight']).read_text())['banks']
    RIDX = {(r['bank'], r['t0'], r['t1'], r['Lidx'], r['t2']): r for r in rows}
    for r in rows: assert ''.join(map(str, FORMS36[r['Lidx']])) == r['L']
    rep = dict(banks={}, problems=[])
    derived = {}
    for bidn, b in S['branches'].items():
        bank = b['bank']; ds = set()
        if b['type'] == 'indep_nonplain':
            for sl in SL:
                li = S['label'][bidn][sl]
                for t2 in range(3):
                    r = RIDX[(bank, int(sl[0]), int(sl[1]), li, t2)]
                    if r['status'] in EX: ds.add(('H', sl, t2, r['rec']))
                    elif r['status'] == 'H36_HIT' and r['rec'] in S['varmap']:
                        for vi in range(9):
                            if bidn in S['varmap'][r['rec']][vi] and lift.get((r['rec'], vi)) == 'EXCLUDED_81': ds.add(('81', sl, t2, r['rec'], vi))
        elif b['type'] == 'dep_nonplain':
            tl = set(tight[bank]['tight_slices'])
            for sl in SL:
                if S['affine'][bidn][sl] and sl in tl: ds.add(('D', sl))
        derived[bidn] = ds
    # ledger side
    lb = led['branches']
    if set(lb) != set(S['branches']): rep['problems'].append('ledger branch id set differs from independent enumeration: %d vs %d' % (len(lb), len(S['branches'])))
    lcert = {}; bad = 0; extra = 0; missing = 0
    for bidn, v in lb.items():
        if bidn not in S['branches']: continue
        if v['type'] != S['branches'][bidn]['type']: rep['problems'].append('type differs ' + bidn)
        if sorted(v['tuples']) != sorted(''.join(map(str, t)) for t in S['branches'][bidn]['tuples']): rep['problems'].append('tuples differ ' + bidn)
        ls = set()
        for c in v['certs']:
            if c[0] == 'H': key = ('H', c[1], c[2], c[3])
            elif c[0] == '81': key = ('81', c[1], c[2], c[3], c[4])
            elif c[0] == 'D': key = ('D', c[1])
            else: key = ('?',) + tuple(map(str, c))
            ls.add(key)
        lcert[bidn] = ls
        bad += len(ls - derived[bidn]); extra += len(derived[bidn] - ls)
    uncovered_ledger = sorted(k for k, ls in lcert.items() if S['branches'][k]['type'] in ('indep_nonplain', 'dep_nonplain') and not (ls & derived[k]))
    uncovered_derived = sorted(k for k, ds in derived.items() if S['branches'][k]['type'] in ('indep_nonplain', 'dep_nonplain') and not ds)
    ledger_missing_branch = sorted(k for k in S['branches'] if S['branches'][k]['type'] in ('indep_nonplain', 'dep_nonplain') and k not in lb)
    for bank in S['banks']:
        bs = [k for k, b in S['branches'].items() if b['bank'] == bank]
        cnt = Counter(S['branches'][k]['type'] for k in bs)
        nonplain = [k for k in bs if S['branches'][k]['type'] in ('indep_nonplain', 'dep_nonplain')]
        kinds = Counter(); first = Counter()
        for k in nonplain:
            for c in derived[k]: kinds[c[0]] += 1
            ks = sorted({c[0] for c in derived[k]}, key=lambda x: {'H': 0, '81': 1, 'D': 2}[x])
            if ks: first[ks[0]] += 1
        ul = [k for k in uncovered_ledger if k.startswith(bank + '|')]; ud = [k for k in uncovered_derived if k.startswith(bank + '|')]
        ok = dict(cnt) == dict(indep_plain=36, dep_plain=1, indep_nonplain=288, dep_nonplain=15) and not ul and not ud and not any(k.startswith(bank + '|') for k in ledger_missing_branch)
        rep['banks'][bank] = dict(counts=dict(cnt), nonplain=len(nonplain), derived_cert_counts=dict(kinds), canonical_kind_H_81_D=dict(first),
                                  uncovered_ledger=ul, uncovered_derived=ud, verdict='CLOSED' if ok else 'OPEN')
    rep['totals'] = dict(branches_nonplain=sum(v['nonplain'] for v in rep['banks'].values()), ledger_certs_not_rederived=bad, derived_certs_not_in_ledger=extra,
                         uncovered_ledger=len(uncovered_ledger), uncovered_derived=len(uncovered_derived), ledger_missing_branch=len(ledger_missing_branch),
                         ledger_total_certs=sum(len(x) for x in lcert.values()), derived_total_certs=sum(len(x) for x in derived.values()))
    rep['uncovered_ledger'] = uncovered_ledger; rep['uncovered_derived'] = uncovered_derived
    rep['all_closed'] = all(v['verdict'] == 'CLOSED' for v in rep['banks'].values()) and not rep['problems'] and bad == 0
    rep['_derived'] = derived; rep['_lcert'] = lcert
    if not quiet:
        print('bank        nonplain  H-certs 81-certs D-certs  uncovered(ledger/derived)  verdict')
        for bank, v in rep['banks'].items():
            k = v['derived_cert_counts']
            print('%-10s %6d %8d %7d %7d   %d / %d   %s' % (bank, v['nonplain'], k.get('H', 0), k.get('81', 0), k.get('D', 0), len(v['uncovered_ledger']), len(v['uncovered_derived']), v['verdict']))
        print('TOTALS', rep['totals'], 'problems', rep['problems'][:3], 'ALL_CLOSED', rep['all_closed'])
    return rep


def write_copy(src, dst, mod=None):
    Path(dst).parent.mkdir(parents=True, exist_ok=True)
    if mod is None:
        Path(dst).write_bytes(Path(src).read_bytes())
    else:
        Path(dst).write_bytes(mod(Path(src).read_bytes()))
    return dst


def selftest(P, S):
    T = SCR / 'teeth'; T.mkdir(parents=True, exist_ok=True)
    out = {}
    base = audit(P, S, quiet=True)
    assert base['all_closed'], 'baseline audit not closed'
    rng = random.Random(20261222)
    led = json.loads(Path(P['ledger']).read_text())
    nonplain = sorted(k for k, v in led['branches'].items() if v['type'] in ('indep_nonplain', 'dep_nonplain'))
    # (i) delete all certificates of 25 random branches in a copy of the ledger
    victims = sorted(rng.sample(nonplain, 25))
    cp = copy.deepcopy(led)
    for k in victims: cp['branches'][k]['certs'] = []; cp['branches'][k]['canonical'] = None
    f = T / 'ledger_del25.json'; f.write_text(json.dumps(cp, separators=(',', ':')), encoding='utf-8', newline='\n')
    r = audit(dict(P, ledger=f), S, quiet=True)
    out['i_delete_25_branches_all_certs'] = dict(victims=victims, reported=r['uncovered_ledger'], exact=(r['uncovered_ledger'] == victims), derived_uncovered=r['uncovered_derived'],
                                                  banks_open=[b for b, v in r['banks'].items() if v['verdict'] != 'CLOSED'])
    # (i-b) delete only the canonical certificate of 25 random branches that have exactly one certificate (if any), and 25 single random certificates
    single = sorted(k for k in nonplain if len(led['branches'][k]['certs']) == 1)
    vb = sorted(rng.sample(single, min(25, len(single))))
    cp = copy.deepcopy(led)
    for k in vb: cp['branches'][k]['certs'] = []; cp['branches'][k]['canonical'] = None
    f = T / 'ledger_del_single_cert.json'; f.write_text(json.dumps(cp, separators=(',', ':')), encoding='utf-8', newline='\n')
    r = audit(dict(P, ledger=f), S, quiet=True)
    out['ib_delete_canonical_of_single_cert_branches'] = dict(n_single_cert_branches=len(single), victims=vb, reported=r['uncovered_ledger'], exact=(r['uncovered_ledger'] == vb))
    cp = copy.deepcopy(led); allc = [(k, i) for k in nonplain for i in range(len(led['branches'][k]['certs']))]
    pick = rng.sample(allc, 25); exp = set()
    for k, i in pick: cp['branches'][k]['certs'][i] = None
    for k in nonplain:
        cp['branches'][k]['certs'] = [c for c in cp['branches'][k]['certs'] if c is not None]
        if not cp['branches'][k]['certs'] and led['branches'][k]['certs']: exp.add(k)
    f = T / 'ledger_del25_random_certs.json'; f.write_text(json.dumps(cp, separators=(',', ':')), encoding='utf-8', newline='\n')
    r = audit(dict(P, ledger=f), S, quiet=True)
    out['ic_delete_25_random_single_certs'] = dict(branches_losing_their_last_cert=sorted(exp), reported=r['uncovered_ledger'], exact=(r['uncovered_ledger'] == sorted(exp)),
                                                   note='random single certificates: branches have many certificates so usually none is uncovered; the audit must equal the harness set')
    # (ii) flip 25 EXCL statuses to H36_HIT in a copy of variants.csv
    rows = read_variants(P['variants'])
    def flipped(recs):
        recs = set(recs)
        def mod(b):
            lines = b.decode('utf-8').split('\r\n' if b'\r\n' in b else '\n'); sep = '\r\n' if b'\r\n' in b else '\n'
            hdr = lines[0].split(','); si = hdr.index('status'); n = 0
            for i in range(1, len(lines)):
                if not lines[i]: continue
                p = lines[i].split(',')
                if int(p[0]) in recs:
                    assert p[si] in EX; p[si] = 'H36_HIT'; lines[i] = ','.join(p); n += 1
            assert n == len(recs)
            return sep.join(lines).encode('utf-8')
        return mod
    def expected_lost(recs):
        recs = set(recs); lost = []
        for k in nonplain:
            if led['branches'][k]['type'] != 'indep_nonplain': continue
            cs = led['branches'][k]['certs']
            if cs and all(c[0] == 'H' and c[3] in recs for c in cs): lost.append(k)
        return sorted(lost)
    exr = [r['rec'] for r in rows if r['status'] in EX]
    rr = sorted(rng.sample(exr, 25))
    f = write_copy(P['variants'], T / 'variants_flip25_random.csv', flipped(rr))
    r = audit(dict(P, variants=f), S, quiet=True)
    out['ii_flip_25_random_EXCL_to_H36_HIT'] = dict(flipped_recs=rr, expected_lost=expected_lost(rr), reported=r['uncovered_derived'], reported_ledger_side=r['uncovered_ledger'],
                                                     exact=(r['uncovered_derived'] == expected_lost(rr) and r['uncovered_ledger'] == expected_lost(rr)),
                                                     ledger_certs_not_rederived=r['totals']['ledger_certs_not_rederived'])
    # (ii-b) targeted: weakest H-only branches first, flip all their H records while the budget of 25 lasts
    hb = sorted((k for k in nonplain if led['branches'][k]['type'] == 'indep_nonplain' and led['branches'][k]['certs'] and all(c[0] == 'H' for c in led['branches'][k]['certs'])),
                key=lambda k: (len(led['branches'][k]['certs']), k))
    chosen = set(); tg = []
    for k in hb:
        need = {c[3] for c in led['branches'][k]['certs']}
        if len(chosen | need) <= 25: chosen |= need; tg.append(k)
    chosen = sorted(chosen)
    f = write_copy(P['variants'], T / 'variants_flip25_targeted.csv', flipped(chosen))
    r = audit(dict(P, variants=f), S, quiet=True)
    el = expected_lost(chosen)
    out['iib_flip_25_targeted'] = dict(flipped_recs=chosen, n_flips=len(chosen), expected_lost=el, n_expected_lost=len(el), reported=r['uncovered_derived'], exact=(r['uncovered_derived'] == el and r['uncovered_ledger'] == el),
                                       banks_open=[b for b, v in r['banks'].items() if v['verdict'] != 'CLOSED'])
    # (iii) flip one tight flag (every one of the 72, one at a time) and a targeted multi-flip
    tj = json.loads(Path(P['tight']).read_text()); res3 = []
    dep = [k for k in nonplain if led['branches'][k]['type'] == 'dep_nonplain']
    def exp_dep(tl_by_bank):
        lost = []
        for k in dep:
            bank = led['branches'][k]['bank']; aff = S['affine'][k]
            if not any(aff[sl] and sl in tl_by_bank[bank] for sl in SL): lost.append(k)
        return sorted(lost)
    base_tl = {b: set(tj['banks'][b]['tight_slices']) for b in tj['banks']}
    for bank in S['banks']:
        for sl in SL:
            cp = copy.deepcopy(tj); tl = set(cp['banks'][bank]['tight_slices'])
            tl ^= {sl}
            cp['banks'][bank]['tight_slices'] = sorted(tl)
            f = T / ('tight_flip_%s_%s.json' % (bank, sl)); f.write_text(json.dumps(cp), encoding='utf-8', newline='\n')
            r = audit(dict(P, tight=f), S, quiet=True)
            tb = {b: set(cp['banks'][b]['tight_slices']) for b in cp['banks']}
            e = exp_dep(tb)
            res3.append(dict(bank=bank, slice=sl, was_tight=(sl in base_tl[bank]), expected=e, reported=r['uncovered_derived'], exact=(r['uncovered_derived'] == e)))
    out['iii_single_tight_flag_flips'] = dict(n=len(res3), all_exact=all(x['exact'] for x in res3), nonempty=[x for x in res3 if x['reported']], examples=res3[:3])
    # worst case multi flip: untight every tight slice that is affine for the dependent branch with the fewest usable slices
    wk = min(dep, key=lambda k: sum(1 for sl in SL if S['affine'][k][sl] and sl in base_tl[led['branches'][k]['bank']]))
    bank = led['branches'][wk]['bank']; kill = [sl for sl in SL if S['affine'][wk][sl] and sl in base_tl[bank]]
    cp = copy.deepcopy(tj); cp['banks'][bank]['tight_slices'] = sorted(base_tl[bank] - set(kill))
    f = T / 'tight_flip_multi.json'; f.write_text(json.dumps(cp), encoding='utf-8', newline='\n')
    r = audit(dict(P, tight=f), S, quiet=True)
    tb = {b: set(cp['banks'][b]['tight_slices']) for b in cp['banks']}
    out['iii_b_multi_flip'] = dict(branch=wk, flipped=[bank + '@' + x for x in kill], expected=exp_dep(tb), reported=r['uncovered_derived'], exact=(r['uncovered_derived'] == exp_dep(tb) and wk in r['uncovered_derived']))
    # (iv) 81-stage mutation: in a copy of lift81_all.csv turn EXCLUDED_81 into HIT_81 for every 81 certificate of the branches that have no H certificate
    only81 = sorted(k for k in nonplain if led['branches'][k]['type'] == 'indep_nonplain' and led['branches'][k]['n_81'] and not led['branches'][k]['n_H'])
    kill = {(c[3], c[4]) for k in only81 for c in led['branches'][k]['certs'] if c[0] == '81'}
    fl = T / 'lift81_flip_only81.csv'
    with open(P['lift'], newline='') as fi, open(fl, 'w', newline='') as fo:
        rd = csv.reader(fi); wr = csv.writer(fo); hdr = next(rd); wr.writerow(hdr); si = hdr.index('status81'); n = 0
        for row in rd:
            if row[0] == 'real' and (int(row[2]), int(row[5])) in kill:
                assert row[si] == 'EXCLUDED_81'; row[si] = 'HIT_81'; n += 1
            wr.writerow(row)
    r = audit(dict(P, lift=fl), S, quiet=True)
    out['iv_flip_81_certificates_of_the_only81_branches'] = dict(n_rows_flipped=n, branches=only81, reported=r['uncovered_derived'], exact=(r['uncovered_derived'] == only81 and r['uncovered_ledger'] == only81),
                                                                 banks_open=[b for b, v in r['banks'].items() if v['verdict'] != 'CLOSED'])
    out['all_pass'] = bool(out['iv_flip_81_certificates_of_the_only81_branches']['exact'] and out['i_delete_25_branches_all_certs']['exact'] and out['ib_delete_canonical_of_single_cert_branches']['exact'] and out['ic_delete_25_random_single_certs']['exact']
                           and out['ii_flip_25_random_EXCL_to_H36_HIT']['exact'] and out['iib_flip_25_targeted']['exact'] and out['iii_single_tight_flag_flips']['all_exact'] and out['iii_b_multi_flip']['exact'])
    return out


if __name__ == '__main__':
    P = dict(DEF)
    a = sys.argv[1:]
    for i, x in enumerate(a):
        if x in ('--ledger', '--variants', '--lift', '--tight'): P[x[2:]] = Path(a[i + 1])
    vrows = read_variants(P['variants'])
    S = get_static(read_variants(DEF['variants']))
    rep = audit(P, S)
    keep = {k: v for k, v in rep.items() if not k.startswith('_')}
    (HERE / 'out' / 'audit_report.json').write_text(json.dumps(keep, indent=1), encoding='utf-8', newline='\n')
    if '--selftest' in a:
        t = selftest(P, S)
        (HERE / 'out' / 'teeth_results.json').write_text(json.dumps(t, indent=1), encoding='utf-8', newline='\n')
        for k, v in t.items():
            if isinstance(v, dict): print(k, {kk: (vv if not isinstance(vv, (list, dict)) or len(str(vv)) < 160 else '...%d items' % len(vv)) for kk, vv in v.items() if kk in ('exact', 'n', 'all_exact', 'n_flips', 'n_expected_lost', 'branch', 'n_single_cert_branches', 'banks_open')})
            else: print(k, v)
