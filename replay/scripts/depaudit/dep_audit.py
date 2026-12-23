"""depaudit steps 1+2: blind exact audit of dependent third gates of the 8 q2 banks.
Pure python (no numpy, no file writes except the output json given as argv[1], and the targets file given as argv[2]).
Chart: y0=f0, y1=f1, y2,y3 = first unit-vector completion (itertools.combinations order) making the 4x4 matrix invertible.
Point index x -> 27*x0+9*x1+3*x2+x3.
"""
import itertools, json, sys

MI = "C:/LAB/SCRATCH/q2paste/q3_work/model_input.json"
OUT = sys.argv[1]
TGT = sys.argv[2]
d = json.load(open(MI))
truth = d["truth"]
banks = [b for b in d["banks"] if b["q"] == 2]
assert len(banks) == 8 and len(truth) == 81


def det_inv3(M):
    n = len(M)
    A = [list(M[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for j in range(n):
        k = next((i for i in range(j, n) if A[i][j] % 3), None)
        if k is None:
            return None
        A[j], A[k] = A[k], A[j]
        s = A[j][j] % 3
        A[j] = [(x * s) % 3 for x in A[j]]
        for i in range(n):
            if i != j and A[i][j] % 3:
                f = A[i][j]
                A[i] = [(A[i][t] - f * A[j][t]) % 3 for t in range(2 * n)]
    return [r[n:] for r in A]


def rref_basis(vecs):
    """return list of (pivot,row) reduced rows (pivot = first nonzero col, normalised to 1), fully reduced."""
    rows = []
    for v in vecs:
        v = list(v)
        for p, r in rows:
            c = v[p]
            if c:
                v = [(a - c * b) % 3 for a, b in zip(v, r)]
        p = next((i for i, a in enumerate(v) if a), None)
        if p is None:
            continue
        if v[p] == 2:
            v = [(2 * a) % 3 for a in v]
        nr = []
        for q, r in rows:
            c = r[p]
            if c:
                r = [(a - c * b) % 3 for a, b in zip(r, v)]
            nr.append((q, r))
        rows = nr + [(p, v)]
    return rows


def reduce_vec(rows, v):
    v = list(v)
    for p, r in rows:
        c = v[p]
        if c:
            v = [(a - c * b) % 3 for a, b in zip(v, r)]
    return v


def rank(vecs):
    return len(rref_basis(vecs))


E = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
res = {}
tgt_lines = []
for b in banks:
    forms = b["forms"]
    Minv = None
    comp = None
    for C in itertools.combinations(range(4), 2):
        Mi = det_inv3([list(r) for r in forms] + [E[c][:] for c in C])
        if Mi is not None:
            Minv, comp = Mi, C
            break
    M = [list(r) for r in forms] + [E[c][:] for c in comp]
    # y[k] vector over the 81 points
    ys = [[0] * 81 for _ in range(4)]
    pts = []
    for i in range(81):
        x = [i // 27, (i // 9) % 3, (i // 3) % 3, i % 3]
        pts.append(x)
        for k in range(4):
            ys[k][i] = sum(M[k][j] * x[j] for j in range(4)) % 3
    one = [1] * 81
    sq = lambda v: [(a * a) % 3 for a in v]
    aff = [one] + ys
    V1 = aff + [sq(ys[0]), sq(ys[1])]
    V1rows = rref_basis(V1)
    assert len(V1rows) == 7, len(V1rows)
    # enumerate u
    members = []  # (a0,a1,c1,c2, status, key)
    groups = {}
    nred = 0
    seen_u = 0
    for a0, a1, c1, c2 in itertools.product(range(3), repeat=4):
        t = (a0, a1, c1, c2)
        if t == (0, 0, 0, 0):
            continue
        fnz = next(x for x in t if x)
        if fnz != 1:  # up to sign
            continue
        seen_u += 1
        u = [(a0 * ys[0][i] + a1 * ys[1][i] + c1 * ys[0][i] ** 2 + c2 * ys[1][i] ** 2) % 3 for i in range(81)]
        u2 = sq(u)
        r = reduce_vec(V1rows, u2)
        if not any(r):
            nred += 1
            members.append((t, "redundant", None))
            continue
        p = next(i for i, a in enumerate(r) if a)
        if r[p] == 2:
            r = [(2 * a) % 3 for a in r]
        key = "".join(map(str, r))
        groups.setdefault(key, []).append((t, u2))
        members.append((t, "ok", key))
    # classify
    classes = []
    for key, mem in groups.items():
        plain = [m for m in mem if m[0][2] == 0 and m[0][3] == 0]
        nonplain = [m for m in mem if not (m[0][2] == 0 and m[0][3] == 0)]
        assert not (plain and nonplain), ("mixed class", b["id"], mem)
        classes.append({"key": key, "plain": bool(plain), "members": [list(m[0]) for m in mem], "u2": [m[1] for m in mem]})
    # slices
    out_classes = []
    for ci, c in enumerate(classes):
        slice_red = {}
        for s0 in range(3):
            for s1 in range(3):
                D = [i for i in range(81) if ys[0][i] != s0 and ys[1][i] != s1]
                assert len(D) == 36
                base = [[v[i] for i in D] for v in aff]
                rb = rank(base)
                assert rb == 5
                flags = []
                for u2 in c["u2"]:
                    ru = rank(base + [[u2[i] for i in D]])
                    flags.append(ru == 5)
                assert len(set(flags)) == 1, ("members of one class disagree on slice", b["id"], s0, s1)
                slice_red["%d%d" % (s0, s1)] = flags[0]
        out_classes.append({"plain": c["plain"], "rep": c["members"][0], "members": c["members"], "n_members": len(c["members"]),
                            "redundant_on_slices": sorted(k for k, v in slice_red.items() if v)})
    out_classes.sort(key=lambda c: (not c["plain"], c["rep"]))
    res[b["id"]] = {"completion_unit_vectors": list(comp), "n_u_up_to_sign": seen_u, "n_redundant_on_81": nred,
                    "n_spaces": len(classes), "n_plain": sum(1 for c in classes if c["plain"]),
                    "n_nonplain": sum(1 for c in classes if not c["plain"]), "classes": out_classes}
    # targets N|D_s in the reference point order of work/tight/gen_targets.py
    for t0 in range(3):
        for t1 in range(3):
            T = []
            for a in range(2):
                for bb in range(2):
                    for c in range(3):
                        for dd in range(3):
                            yv = [(a + t0 + 1) % 3, (bb + t1 + 1) % 3, c, dd]
                            x = [sum(Minv[i][j] * yv[j] for j in range(4)) % 3 for i in range(4)]
                            T.append(truth[27 * x[0] + 9 * x[1] + 3 * x[2] + x[3]])
            tgt_lines.append("%s@%d%d %s" % (b["id"], t0, t1, " ".join(map(str, T))))
    print(b["id"], "spaces", len(classes), "plain", res[b["id"]]["n_plain"], "nonplain", res[b["id"]]["n_nonplain"], "redundant-on-81", nred,
          "u", seen_u)
json.dump(res, open(OUT, "w", newline="\n"), indent=1)
open(TGT, "w", newline="\n").write("\n".join(tgt_lines) + "\n")
