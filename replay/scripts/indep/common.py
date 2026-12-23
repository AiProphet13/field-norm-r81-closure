"""Shared helpers for the 'indep' pipeline (independent-direction cases, S24 -> H36).
Chart/group logic is re-implemented from the pack's q2_reuse_prepare.py (read in full); same conventions:
 y = (f0(X), f1(X), C1, C2) coordinates of the bank, chart w: w0=y0-t0, w1=y1-t1, w2=L.(y-st)-t2, w3=C.(y-st).
 S24 = {w0,w1,w2 in {1,2}, w3 free}; H36 adds {w2=0}.
"""
import numpy as np, itertools, json
from pathlib import Path
PACK = Path('C:/LAB/SCRATCH/q2paste/q3_work')
d = json.loads((PACK / 'model_input.json').read_text())
TRUTH = np.array(d['truth'], dtype=np.int16)
BANKS = [r for r in d['banks'] if r['q'] == 2]
pts = np.array(list(itertools.product(range(3), repeat=4)), dtype=np.int16)
H = np.array(list(itertools.product((1, 2), (1, 2), (1, 2), range(3))), dtype=np.int16)
ix = np.array([27, 9, 3, 1], dtype=np.int16)
HI = H @ ix
hidx = {tuple(y): i for i, y in enumerate(H)}
perm = []; transformations = []
for pr in itertools.permutations(range(3)):
    for sg in itertools.product((1, 2), repeat=3):
        v = H[:, pr] * np.array(sg) % 3
        for sh in itertools.product(range(3), repeat=3):
            for sc in (1, 2):
                for b in range(3):
                    w = (H[:, :3] @ np.array(sh) + sc * H[:, 3] + b) % 3
                    perm.append([hidx[tuple(t)] for t in np.column_stack((v, w))])
                    A = np.zeros((4, 4), dtype=np.int16); A[np.arange(3), list(pr)] = sg; A[3] = (*sh, sc)
                    transformations.append((A.copy(), np.array([0, 0, 0, b], dtype=np.int16)))
perm = np.array(perm, dtype=np.int16)
assert len(np.unique(perm, axis=0)) == 7776
Bm = np.column_stack((np.ones(24, dtype=np.int16), H))


def inv(A):
    A = np.concatenate((A.copy() % 3, np.eye(len(A), dtype=np.int16)), axis=1)
    for j in range(len(A)):
        k = next((i for i in range(j, len(A)) if A[i, j]), None)
        if k is None: return
        A[[j, k]] = A[[k, j]]; A[j] = A[j] * A[j, j] % 3
        for i in range(len(A)):
            if i != j: A[i] = (A[i] - A[i, j] * A[j]) % 3
    return A[:, len(A):]


for rows in itertools.combinations(range(24), 5):
    _I = inv(Bm[list(rows)])
    if _I is not None: break
P = (np.eye(24, dtype=np.int16)) % 3
P[:, list(rows)] = (P[:, list(rows)] - Bm @ _I) % 3
P32 = P.astype(np.int32).T.copy()
pw = 3 ** np.arange(24, dtype=np.int64)


def encode(t):
    return int((t.astype(np.int32) @ P32 % 3) @ pw)


def match_orbit(t):
    q = (t[perm].astype(np.int32) @ P32) % 3
    return q @ pw, ((-q) % 3) @ pw


def canon(t):
    a, b = match_orbit(t)
    return int(min(a.min(), b.min()))


FORMS36 = [v for v in itertools.product(range(3), repeat=4) if any(v[2:]) and next(x for x in v if x) == 1]
assert len(FORMS36) == 36
EYE = np.eye(4, dtype=np.int16).tolist()
SLICES = [(a, b) for a in range(3) for b in range(3)]


def pack_slice(bank_id):
    return (0, 1) if bank_id in ('q2-0-5', 'q2-0-30') else (0, 0)


def bank_I(r):
    for C in itertools.combinations(EYE, 2):
        I = inv(np.array(r['forms'] + list(C), dtype=np.int16))
        if I is not None: return I


def chart_J(L):
    for C in itertools.combinations(EYE, 1):
        J = inv(np.array([[1, 0, 0, 0], [0, 1, 0, 0], list(L), *C], np.int16))
        if J is not None: return J


def build_v81(truth, I, J, st, t2):
    """81-vector in chart w (index = w0*27+w1*9+w2*3+w3) of the function 'truth' (indexed by X)."""
    old = ((pts + np.array([0, 0, t2, 0])) @ J.T + np.array([st[0], st[1], 0, 0])) % 3
    return truth[(old @ I.T % 3) @ ix]


def match_to_ref(v81, ref24, tables):
    """tables = dict key->(perm index, sign) from match_orbit(ref24). Return (v81 in ref chart, face mask)."""
    key = encode(v81[HI])
    gi, sg = tables[key]
    A, b = transformations[gi]; AI = inv(A)
    z = ((pts - b) @ AI.T) % 3
    vi = (sg * v81[z @ ix]) % 3
    assert encode(vi[HI]) == encode(ref24)
    fc = int(np.flatnonzero(A[:3, 2])[0])
    return vi.astype(np.int16), 1 << fc


def ref_tables(ref24):
    a, b = match_orbit(ref24)
    t = {}
    for i, k in enumerate(a): t.setdefault(int(k), (i, 1))
    for i, k in enumerate(b): t.setdefault(int(k), (i, 2))
    return t
