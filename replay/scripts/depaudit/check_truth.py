"""Check truth[] of model_input.json = x^40 in F81 = F3[t]/(t^4+t-1), index 27*c0+9*c1+3*c2+c3 with x = c0 + c1 t + c2 t^2 + c3 t^3."""
import json

d = json.load(open("C:/LAB/SCRATCH/q2paste/q3_work/model_input.json"))
truth = d["truth"]


def mul(a, b):
    r = [0] * 7
    for i in range(4):
        for j in range(4):
            r[i + j] = (r[i + j] + a[i] * b[j]) % 3
    # t^4 = 1 - t  (t^4 + t - 1 = 0 => t^4 = -t + 1)
    for k in range(6, 3, -1):
        c = r[k]
        if c:
            r[k] = 0
            r[k - 4] = (r[k - 4] + c) % 3
            r[k - 3] = (r[k - 3] - c) % 3
    return r[:4]


def power(a, e):
    res = [1, 0, 0, 0]
    base = a
    while e:
        if e & 1:
            res = mul(res, base)
        base = mul(base, base)
        e >>= 1
    return res


bad = 0
for i in range(81):
    x = [i // 27, (i // 9) % 3, (i // 3) % 3, i % 3]
    p = power(x, 40)
    assert p[1] == p[2] == p[3] == 0
    if p[0] != truth[i]:
        bad += 1
print("mismatches", bad, "of 81; values", sorted(set(truth)))
# t^4+t-1 irreducible check: no root and no quadratic factor => check order of t divides 80 and field has 81 elements via t^81 == t
t = [0, 1, 0, 0]
print("t^81==t", power(t, 81) == t, "t^9==t", power(t, 9) == t, "t^3==t", power(t, 3) == t)
