"""prep.py OUTDIR [slices=all|pack]  -> records of the real N: bank x slice x L x t2, canonical orbit keys, orbit reps.
Writes OUTDIR/records.npz and OUTDIR/cls_in.txt (one line per orbit representative: id v0..v23)."""
import sys, time, numpy as np, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
mode = sys.argv[2] if len(sys.argv) > 2 else 'all'
recs = []  # (bank, st0, st1, Lidx, t2)
V = []; KEY = []; ENC = []
t0 = time.time()
for r in BANKS:
    I = bank_I(r)
    sts = SLICES if mode == 'all' else [pack_slice(r['id'])]
    for st in sts:
        for li, L in enumerate(FORMS36):
            J = chart_J(L)
            for t2 in range(3):
                v = build_v81(TRUTH, I, J, st, t2)
                v24 = v[HI]
                recs.append((r['id'], st[0], st[1], li, t2)); V.append(v.astype(np.int8))
                KEY.append(canon(v24)); ENC.append(encode(v24))
    print(r['id'], len(recs), round(time.time() - t0, 1), flush=True)
V = np.array(V); KEY = np.array(KEY, dtype=np.int64); ENC = np.array(ENC, dtype=np.int64)
np.savez_compressed(out / 'records.npz', V=V, KEY=KEY, ENC=ENC, recs=np.array([f'{a} {b} {c} {d} {e}' for a, b, c, d, e in recs]))
uk, first = np.unique(KEY, return_index=True)
# order orbits: those containing a pack-slice record first
packset = {i for i, rc in enumerate(recs) if (rc[1], rc[2]) == pack_slice(rc[0])}
prio = {}
for i, k in enumerate(KEY):
    prio[k] = min(prio.get(k, 9), 0 if i in packset else 1)
order = sorted(uk.tolist(), key=lambda k: (prio[k], k))
firstidx = {k: int(np.flatnonzero(KEY == k)[0]) for k in order}
with open(out / 'cls_in.txt', 'w') as f:
    f.write(f'{len(order)}\n')
    for oi, k in enumerate(order):
        v24 = V[firstidx[k]][HI]
        f.write(f'o{oi} ' + ' '.join(map(str, v24.tolist())) + '\n')
json.dump({'orbit_keys': order, 'rep_record': [firstidx[k] for k in order], 'n_records': len(recs), 'n_orbits': len(order),
           'n_pack_orbits': sum(1 for k in order if prio[k] == 0)}, open(out / 'orbits.json', 'w'))
print('records', len(recs), 'orbits', len(order), 'pack-slice orbits', sum(1 for k in order if prio[k] == 0), round(time.time() - t0, 1))
