"""ledger_core.py : exact F3 linear algebra on the 81 points of the q2 banks (worker "ledger").
Functions are 81-vectors indexed by the X point index 27*x0+9*x1+3*x2+x3 (itertools.product order).
Bank chart: y = M X with M = rows [f0, f1, C1, C2] (C = first pair of unit vectors, as common.py bank_I).
Branch tuple (a0,a1,a2,a3,c1,c2): u = a.y + c1*y0^2 + c2*y1^2 ; tuples are sign-normalised (first nonzero = 1)."""
import itertools, json
import numpy as np
from pathlib import Path

PROJ = Path('C:/LAB/CLOSURE')
MODEL = Path('C:/LAB/SCRATCH/q2paste/q3_work/model_input.json')
PTS = np.array(list(itertools.product(range(3), repeat=4)), dtype=np.int64)
ALL4 = PTS.copy()
EYE = [list(r) for r in np.eye(4, dtype=int)]
FORMS36 = [v for v in itertools.product(range(3), repeat=4) if any(v[2:]) and next(x for x in v if x) == 1]
assert len(FORMS36) == 36
SLICES = [(a, b) for a in range(3) for b in range(3)]


def rref3(rows):
    M = np.array(rows, dtype=np.int64) % 3
    r = 0
    for c in range(M.shape[1]):
        if r >= M.shape[0]: break
        nz = np.flatnonzero(M[r:, c])
        if len(nz) == 0: continue
        k = r + nz[0]
        if k != r: M[[r, k]] = M[[k, r]]
        M[r] = (M[r] * M[r, c]) % 3
        for i in range(M.shape[0]):
            if i != r and M[i, c]: M[i] = (M[i] - M[i, c] * M[r]) % 3
        r += 1
    return M[:r]


def rank3(rows): return len(rref3(rows))


def inv3(M):
    n = len(M)
    A = np.concatenate((np.array(M, dtype=np.int64) % 3, np.eye(n, dtype=np.int64)), axis=1)
    for j in range(n):
        k = next((i for i in range(j, n) if A[i, j]), None)
        if k is None: return None
        A[[j, k]] = A[[k, j]]; A[j] = A[j] * A[j, j] % 3
        for i in range(n):
            if i != j and A[i, j]: A[i] = (A[i] - A[i, j] * A[j]) % 3
    return A[:, n:]


def load_banks():
    d = json.loads(MODEL.read_text())
    out = {}
    for r in d['banks']:
        if r['q'] != 2: continue
        for C in itertools.combinations(EYE, 2):
            M = np.array(r['forms'] + [list(c) for c in C], dtype=np.int64)
            if rank3(M) == 4: break
        Y = (PTS @ M.T) % 3
        out[r['id']] = dict(id=r['id'], forms=r['forms'], M=M, Y=Y)
    return out, np.array(d['truth'], dtype=np.int64)


def norm_tuple(t):
    t = [int(x) % 3 for x in t]
    f = next((x for x in t if x), 0)
    if f == 2: t = [(-x) % 3 for x in t]
    return tuple(t)


def tuples364():
    return [t for t in itertools.product(range(3), repeat=6) if any(t) and next(x for x in t if x) == 1]


def u_of(Y, t):
    return (Y @ np.array(t[:4]) + t[4] * Y[:, 0] ** 2 + t[5] * Y[:, 1] ** 2) % 3


def base_rows(Y):
    return [np.ones(81, dtype=np.int64)] + [Y[:, j] for j in range(4)] + [Y[:, 0] ** 2 % 3, Y[:, 1] ** 2 % 3]


def enum_branches(Y):
    """returns (groups: dict key-> list of tuples, redundant list). Key = bytes of RREF of V3 = span(1,y,y0^2,y1^2,u^2)."""
    base = base_rows(Y)
    assert rank3(base) == 7
    groups = {}; red = []
    for t in tuples364():
        u = u_of(Y, t)
        R = rref3(base + [(u * u) % 3])
        if len(R) == 7: red.append(t); continue
        groups.setdefault(R.astype(np.int8).tobytes(), []).append(t)
    return groups, red


def exact_L(Y, u, s):
    """exact linear part (4-vector over F3) of u on D_s={y0!=s0,y1!=s1}: unique L with u - L.y constant on D_s."""
    D = (Y[:, 0] != s[0]) & (Y[:, 1] != s[1])
    R = (u[D][None, :] - ALL4 @ Y[D].T) % 3
    ok = np.all(R == R[:, :1], axis=1)
    idx = np.flatnonzero(ok)
    assert len(idx) == 1, (s, idx)
    return tuple(int(x) for x in ALL4[idx[0]])


def label_at(Y, t, s):
    """(Lidx, sign) : normalised slice label (index in FORMS36) of the branch tuple t at slice s; sign 1 or 2 (L_exact = sign*Lnorm)."""
    L = exact_L(Y, u_of(Y, t), s)
    f = next(x for x in L if x)
    sg = 1 if f == 1 else 2
    Ln = tuple((x * sg) % 3 for x in L)
    return FORMS36.index(Ln), sg


class Design:
    """solve  W = coef . [1,y0,y1,y2,y3,y0^2,y1^2]  on the 81 points exactly (7 pivot rows + full residual check)."""
    def __init__(self, Y):
        self.D = np.column_stack([np.ones(81, dtype=np.int64), Y, Y[:, 0] ** 2 % 3, Y[:, 1] ** 2 % 3]) % 3
        rows = []
        for i in range(81):
            if rank3(self.D[rows + [i]]) == len(rows) + 1:
                rows.append(i)
            if len(rows) == 7: break
        self.rows = rows
        self.Dinv = inv3(self.D[rows])
        assert self.Dinv is not None

    def solve(self, W):
        W = np.asarray(W) % 3
        coef = (W[..., self.rows] @ self.Dinv.T) % 3          # coef[..., k] : W[rows] = D[rows] coef -> coef = Dinv W[rows]
        res = (coef @ self.D.T - W) % 3
        assert not res.any(), 'gate argument not in affine+<y0^2,y1^2>'
        return coef


def signed_perm_A3(pr, sg):
    A3 = np.zeros((3, 3), dtype=np.int64)
    for i in range(3): A3[i, pr[i]] = sg[i]
    return A3


def face_info(A3):
    fc = int(np.flatnonzero(A3[:, 2])[0])
    j0, j1 = [j for j in range(3) if j != fc]
    return fc, j0, j1


def variant_branches(Y, des, s, t2, Ls, A3, vis=range(9)):
    """gate-3 argument of lift81q2 variant vi (c1'=vi%3 on ref coord j0, c2'=vi//3 on j1, j0<j1 the coordinates other than fc),
    transported back to bank-chart y coordinates through the record's transform p = A z (z = chart w, w0=y0-s0, w1=y1-s1, w2=L.(y-st)-t2),
    decomposed as a.y + c1*y0^2 + c2*y1^2 + const.  Ls: (n,4).  Returns int array (n, len(vis), 6) of sign-normalised tuples."""
    Ls = np.atleast_2d(np.array(Ls, dtype=np.int64))
    ys = Y - np.array([s[0], s[1], 0, 0])          # (81,4): y - st
    z0 = ys[:, 0]; z1 = ys[:, 1]
    z2 = (Ls @ ys.T - t2) % 3                       # (n,81)
    Z = np.stack([np.broadcast_to(z0, z2.shape), np.broadcast_to(z1, z2.shape), z2])   # (3,n,81)
    P = np.einsum('jk,knm->jnm', A3, Z) % 3         # ref coordinates p_j = sum_k A3[j,k] z_k
    fc, j0, j1 = face_info(A3)
    out = np.zeros((len(Ls), len(list(vis)), 6), dtype=np.int64)
    for q, vi in enumerate(vis):
        c1p, c2p = vi % 3, vi // 3
        W = (P[fc] + c1p * (P[j0] ** 2 - 1) + c2p * (P[j1] ** 2 - 1)) % 3     # (n,81)
        coef = des.solve(W)                                                   # (n,7): const, a0..a3, c1, c2
        T = coef[:, 1:]
        assert (T != 0).any(axis=1).all(), 'zero gate argument'
        f = T[np.arange(len(T)), (T != 0).argmax(axis=1)]          # first nonzero coefficient (1 or 2); 2*2=1 so multiplying by f normalises
        out[:, q, :] = (T * f[:, None]) % 3
    return out


def tkey(t):
    k = 0
    for x in t: k = k * 3 + int(x)
    return k


def tstr(t): return ''.join(str(int(x)) for x in t)
