"""Build the 72 (bank, slice) targets on H36 plus controls.  Pure python, no numpy.
Point order on D: idx=((a*2+b)*3+c)*3+d, a=y0-t0-1 in {0,1}, b=y1-t1-1 in {0,1}, c=y2, d=y3.
Output: targets.txt, lines 'label v0 ... v35'.
"""
import itertools, json, random, sys
from pathlib import Path

MI = "C:/LAB/SCRATCH/q2paste/q3_work/model_input.json"
OUT = Path(sys.argv[1])
d = json.load(open(MI))
truth = d["truth"]
banks = [b for b in d["banks"] if b["q"] == 2]


def inv3(M):
    n = len(M)
    A = [list(M[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for j in range(n):
        k = next((i for i in range(j, n) if A[i][j] % 3), None)
        if k is None:
            return None
        A[j], A[k] = A[k], A[j]
        s = A[j][j] % 3
        A[j] = [(x * s) % 3 for x in A[j]]  # s*s==1 mod 3
        for i in range(n):
            if i != j and A[i][j] % 3:
                f = A[i][j]
                A[i] = [(A[i][t] - f * A[j][t]) % 3 for t in range(2 * n)]
    return [r[n:] for r in A]


E = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
lines = []
meta = []
for b in banks:
    Minv = None
    for C in itertools.combinations(E, 2):
        Minv = inv3([list(r) for r in b["forms"]] + [list(c) for c in C])
        if Minv is not None:
            break
    assert Minv is not None
    for t0 in range(3):
        for t1 in range(3):
            T = []
            for a in range(2):
                for bb in range(2):
                    for c in range(3):
                        for dd in range(3):
                            y = [(a + t0 + 1) % 3, (bb + t1 + 1) % 3, c, dd]
                            x = [sum(Minv[i][j] * y[j] for j in range(4)) % 3 for i in range(4)]
                            # sanity: forms evaluate to y0,y1
                            for k in range(2):
                                assert sum(b["forms"][k][j] * x[j] for j in range(4)) % 3 == y[k]
                            T.append(truth[27 * x[0] + 9 * x[1] + 3 * x[2] + x[3]])
            assert len(T) == 36
            lab = "%s@%d%d" % (b["id"], t0, t1)
            lines.append(lab + " " + " ".join(map(str, T)))

# controls on the universal grid
pts = [(a, b, c, dd) for a in range(2) for b in range(2) for c in range(3) for dd in range(3)]
one = [1] * 36
V0 = [one] + [[p[k] for p in pts] for k in range(4)]
rng = random.Random(20261222)


def comb(gens):
    v = [0] * 36
    for g in gens:
        c = rng.randrange(3)
        for i in range(36):
            v[i] = (v[i] + c * g[i]) % 3
    return v


def chain(k):
    gens = [g[:] for g in V0]
    for _ in range(k):
        u = comb(gens)
        gens.append([(x * x) % 3 for x in u])
    # force nonzero coefficient on last gate
    t = comb(gens[:-1])
    last = gens[-1]
    cl = 1 + rng.randrange(2)
    return [(t[i] + last[i] * cl) % 3 for i in range(36)] if k else t


for k in (1, 2, 3, 4):
    for rep in range(3):
        lines.append("CTRL_chain%d_%d %s" % (k, rep, " ".join(map(str, chain(k)))))
for rep in range(3):
    lines.append("CTRL_chain5_%d %s" % (rep, " ".join(map(str, chain(5)))))
for rep in range(2):
    lines.append("CTRL_random_%d %s" % (rep, " ".join(str(rng.randrange(3)) for _ in range(36))))
OUT.write_text("\n".join(lines) + "\n")
print(len(lines), "targets")
