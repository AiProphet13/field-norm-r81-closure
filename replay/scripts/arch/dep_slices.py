"""dep_slices.py - for the 15 non-plain dependent V2 spaces: on which of the 9 slices is g3 affine on D
(=> closed by D-tightness cost5>=5 alone) and on which is it base6? Checks the closed formula
y0y1-coefficient on D = (a - s0*c1)*(b - s1*c2)  for u3 = a*y0 + b*y1 + c1*y0^2 + c2*y1^2 (gauge tg=0)."""
import itertools, json
import numpy as np

pts = np.array(list(itertools.product(range(3), repeat=4)), dtype=np.int16)
Y = pts  # y = x coordinates are fine here: only functions of (y0,y1) and affine ones matter
ones = np.ones(81, dtype=np.int16)

def rref(rows):
    A = np.array(rows, dtype=np.int16) % 3
    r = 0
    for c in range(A.shape[1]):
        if r >= A.shape[0]:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        k = nz[0] + r
        if k != r:
            A[[r, k]] = A[[k, r]]
        A[r] = (A[r] * A[r, c]) % 3
        for i in range(A.shape[0]):
            if i != r and A[i, c]:
                A[i] = (A[i] - A[i, c] * A[r]) % 3
        r += 1
    return A[:r]

def key(rows):
    return rref(rows).tobytes()

aff = [ones, Y[:, 0], Y[:, 1], Y[:, 2], Y[:, 3]]
g1 = Y[:, 0] ** 2 % 3
g2 = Y[:, 1] ** 2 % 3
V1 = aff + [g1, g2]
y0y1 = Y[:, 0] * Y[:, 1] % 3
spaces = {}
for a, b, c1, c2 in itertools.product(range(3), repeat=4):
    u = (a * Y[:, 0] + b * Y[:, 1] + c1 * g1 + c2 * g2) % 3
    if len(rref(V1 + [u * u % 3])) == 7:
        continue  # redundant
    spaces.setdefault(key(V1 + [u * u % 3]), []).append((a, b, c1, c2))
assert len(spaces) == 16
mism = 0
table = []
for k, tuples in spaces.items():
    plain = any(t[2] == 0 and t[3] == 0 for t in tuples)
    row = []
    for s0 in range(3):
        for s1 in range(3):
            Dm = (Y[:, 0] != s0) & (Y[:, 1] != s1)
            aD = [v[Dm] for v in aff]
            g3 = None
            kinds = set()
            for (a, b, c1, c2) in tuples:
                u = (a * Y[:, 0] + b * Y[:, 1] + c1 * g1 + c2 * g2) % 3
                g3 = u * u % 3
                affine = len(rref(aD + [g3[Dm]])) == 5
                pred_affine = ((a - s0 * c1) * (b - s1 * c2)) % 3 == 0
                if affine != pred_affine:
                    mism += 1
                kinds.add("affine" if affine else "base6")
            assert len(kinds) == 1
            row.append(kinds.pop())
    table.append({"plain": plain, "tuples": tuples[:2], "affine_slices": [i for i, x in enumerate(row) if x == "affine"]})
nonplain = [t for t in table if not t["plain"]]
res = {
    "spaces": len(table), "nonplain": len(nonplain), "formula_mismatches": mism,
    "plain_affine_slice_count": [len(t["affine_slices"]) for t in table if t["plain"]],
    "nonplain_affine_slice_counts": sorted(len(t["affine_slices"]) for t in nonplain),
    "nonplain_base6_per_slice": [sum(1 for t in nonplain if i not in t["affine_slices"]) for i in range(9)],
    "min_affine_slices": min(len(t["affine_slices"]) for t in nonplain),
    "slice_index": "i = 3*s0 + s1",
    "table": table,
}
# any set of >=7 tight slices hits every nonplain branch's affine set?
import itertools as it
worst = None
for bad in it.combinations(range(9), 2):
    tight = set(range(9)) - set(bad)
    if any(not (tight & set(t["affine_slices"])) for t in nonplain):
        worst = bad
        break
res["any_two_nontight_slices_still_cover_all_dep_branches"] = worst is None
res["first_failing_pair_of_nontight_slices"] = worst
# how many non-tight slices can be tolerated
for m in range(1, 9):
    ok = True
    for bad in it.combinations(range(9), m):
        tight = set(range(9)) - set(bad)
        if any(not (tight & set(t["affine_slices"])) for t in nonplain):
            ok = False
            break
    res["tolerates_%d_nontight_slices" % m] = ok
    if not ok:
        break
with open("C:/LAB/CLOSURE/work/arch/dep_slices_result.json", "w", newline="\n") as f:
    json.dump(res, f, indent=1)
print({k: v for k, v in res.items() if k != "table"})
