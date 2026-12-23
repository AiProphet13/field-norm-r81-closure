"""prepctl.py OUTDIR NCONTROLS SEED : planted random valid 7-gate circuits of q2 shape (bank forms f0,f1 as first-layer gates,
independent third gate with random c1,c2,ell,b, gates 4..7 random with nonzero biases and nonzero coefficient on the previous gate,
random readout with nonzero g7 coefficient).  For every control and EVERY slice the exact linear part L3 of u3 on D is solved
numerically, the control truth table replaces N, and the record is built by the same build_v81 as the real records (M7).
Writes the same files as prep.py (records.npz, orbits.json, cls_in.txt) + ctl_meta.json."""
import sys, time, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
NC = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
LIDX = {l: i for i, l in enumerate(FORMS36)}
ALLL = np.array(list(itertools.product(range(3), repeat=4)), dtype=np.int16)


def norm(L):
    L = [int(x) % 3 for x in L]
    f = next((x for x in L if x), 0)
    if f == 2: L = [(-x) % 3 for x in L]
    return tuple(L)


recs = []; V = []; KEY = []; ENC = []; meta = []
for k in range(NC):
    r = BANKS[k % 8]; I = bank_I(r); F = inv(I)
    f0 = np.array(r['forms'][0], dtype=np.int64); f1 = np.array(r['forms'][1], dtype=np.int64)
    x = pts.astype(np.int64)
    while True:
        e0, e1 = rng.integers(0, 3, 2)
        g1 = (x @ f0 + e0) ** 2 % 3; g2 = (x @ f1 + e1) ** 2 % 3
        ell = rng.integers(0, 3, 4); b3 = int(rng.integers(0, 3)); c1, c2 = (int(a) for a in rng.integers(0, 3, 2))
        u3 = (x @ ell + c1 * g1 + c2 * g2 + b3) % 3
        G = [g1, g2, u3 * u3 % 3]
        for j in range(4, 8):
            a = rng.integers(0, 3, 4); cg = rng.integers(0, 3, len(G)); cg[-1] = rng.integers(1, 3); bj = int(rng.integers(1, 3))
            u = (x @ a + sum(int(c) * g for c, g in zip(cg, G)) + bj) % 3
            G.append(u * u % 3)
        ra = rng.integers(0, 3, 4); rc = int(rng.integers(0, 3)); rg = rng.integers(0, 3, 7); rg[6] = rng.integers(1, 3)
        truth = ((x @ ra + rc + sum(int(c) * g for c, g in zip(rg, G))) % 3).astype(np.int16)
        # exact linear part of u3 on every slice
        y = (x @ F.T.astype(np.int64)) % 3
        Ls = {}
        okc = True
        for s in SLICES:
            D = (y[:, 0] != s[0]) & (y[:, 1] != s[1])
            sol = [L for L in ALLL if len(set(((u3 - y @ L.astype(np.int64)) % 3)[D])) == 1]
            assert len(sol) == 1, (k, s, sol)
            Ls[s] = norm(sol[0])
            if not any(Ls[s][2:]) or Ls[s] not in LIDX: okc = False
        if okc: break
    pk = pack_slice(r['id'])
    # check the relabel formula L_s = L_s* + c1 (t0*-t0) e0 + c2 (t1*-t1) e1 (sign normalised)
    formula_ok = True
    for s in SLICES:
        # u3 = ell' + c1 f0^2 + c2 f1^2 + b ; (c1,c2) can flip sign together with ell when L was negated by norm
        cand = []
        for sg in (1, 2):
            L2 = [sg * v for v in Ls[pk]]
            L2[0] += c1 * (pk[0] - s[0]); L2[1] += c2 * (pk[1] - s[1])
            cand.append(norm(L2))
        if Ls[s] not in cand: formula_ok = False
    ids = []
    for s in SLICES:
        li = LIDX[Ls[s]]; J = chart_J(Ls[s])
        for t2 in range(3):
            v = build_v81(truth, I, J, s, t2)
            ids.append(len(recs)); recs.append('ctl%d %s %d %d %d %d' % (k, r['id'], s[0], s[1], li, t2)); V.append(v.astype(np.int8))
            KEY.append(canon(v[HI])); ENC.append(encode(v[HI]))
    meta.append(dict(ctl=k, bank=r['id'], c1=c1, c2=c2, e=[int(e0), int(e1)], L_by_slice={'%d%d' % s: list(Ls[s]) for s in SLICES},
                     relabel_formula_ok=formula_ok, records=ids, nonzero_truth=bool(truth.any())))
V = np.array(V); KEY = np.array(KEY, dtype=np.int64); ENC = np.array(ENC, dtype=np.int64)
np.savez_compressed(out / 'records.npz', V=V, KEY=KEY, ENC=ENC, recs=np.array(recs))
uk = np.unique(KEY); order = sorted(uk.tolist()); firstidx = {k: int(np.flatnonzero(KEY == k)[0]) for k in order}
with open(out / 'cls_in.txt', 'w', newline='\n') as f:
    f.write('%d\n' % len(order))
    for oi, k in enumerate(order): f.write('o%d ' % oi + ' '.join(map(str, V[firstidx[k]][HI].tolist())) + '\n')
json.dump({'orbit_keys': order, 'rep_record': [firstidx[k] for k in order], 'n_records': len(recs), 'n_orbits': len(order)}, open(out / 'orbits.json', 'w'))
json.dump(meta, open(out / 'ctl_meta.json', 'w'))
print('controls', NC, 'records', len(recs), 'orbits', len(order), 'relabel formula ok', sum(m['relabel_formula_ok'] for m in meta))
