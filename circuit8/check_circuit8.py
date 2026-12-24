#!/usr/bin/env python3
"""check_circuit8.py - check that an 8-gate square circuit computes the field norm on F81.

Claim checked (upper bound only):  the circuit in norm8_circuit.json has exactly 8 square
gates and computes N(X) = X^40 on all 81 elements X of F81 = F3[t]/(t^4 + t - 1).
This shows R(N81/3) <= 8.  It shows NOTHING about a lower bound.

Python standard library only.  Uses its own F81 arithmetic (nothing is imported from the
rest of this repository).

Usage:
    python check_circuit8.py [circuit.json] [model_input.json]
    python check_circuit8.py --selftest [circuit.json] [model_input.json]
Defaults: norm8_circuit.json next to this file, and ../replay/inputs/model_input.json.
Last output line is "RESULT: PASS" or "RESULT: FAIL"; exit code 0 or 1.

Circuit file format (the gate shape of the Lean model of the sibling repository r4-le-15-lean4):
    {"n": 4,
     "gates": [ {"inp": [4 coefficients], "prev": [coefficients on EARLIER gates], "const": c}, ... ],
     "out":   {"inp": [0, 0, 0, 0], "prev": [coefficients on ALL gates], "const": c}}
    gate j has value (inp . x + prev . (gate values 0..j-1) + const)^2   over F3   (a square)
    output is the affine combination prev . (gate values 0..7) + const   (NOT squared; no input term)
    all coefficients are in {0, 1, 2}; gate j has exactly j entries in "prev"; out has 8.
    The README of this repository defines the output as "affine in the gates", so out.inp must be all zeros
    (the Lean model of the sibling repository also lets the output read the inputs; this circuit does not need that).
    The file must have exactly the keys n (the integer 4), gates and out, and no key may occur twice.

Point indexing: an input vector x = (a0, a1, a2, a3) stands for the field element
X = a0 + a1*t + a2*t^2 + a3*t^3, and has index 27*a0 + 9*a1 + 3*a2 + a3 (a0 is the
coefficient of 1 and is the most significant digit).  The second target is the list
"truth" (81 values in {0,1,2}) of replay/inputs/model_input.json, which the rest of the
repository uses; it is indexed the same way, truth[27*a0 + 9*a1 + 3*a2 + a3] = N(X).
The checker compares the circuit with BOTH targets (its own X^40 and the "truth" list)
and also compares the two targets with each other; any disagreement is a FAIL.

--selftest: for each coefficient of each gate and of the output, add 1 mod 3 and require
that the check FAILS on the mutated circuit.  Some coefficients can be redundant, so not
every mutant has to be detected; the undetected ones are listed.  It also checks that the
check rejects a circuit with a wrong number of gates and with a gate that reads a later gate.
"""
import copy
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CIRCUIT = os.path.join(HERE, "norm8_circuit.json")
DEFAULT_MODEL = os.path.join(HERE, "..", "replay", "inputs", "model_input.json")

NGATES = 8
NIN = 4


# ---------------------------------------------------------------- F81 arithmetic (own code)
# An element is a tuple (a0, a1, a2, a3) of F3 coefficients of 1, t, t^2, t^3.
# Reduction rule from t^4 + t - 1 = 0:  t^4 = 1 - t  (i.e. t^4 = 1 + 2t over F3).

def f81_mul(x, y):
    prod = [0] * 7
    for i in range(4):
        for j in range(4):
            prod[i + j] = (prod[i + j] + x[i] * y[j]) % 3
    for k in range(6, 3, -1):          # replace t^k by t^(k-4) * (1 - t)
        c = prod[k]
        prod[k] = 0
        prod[k - 4] = (prod[k - 4] + c) % 3
        prod[k - 3] = (prod[k - 3] - c) % 3
    return tuple(prod[:4])


def f81_pow(x, e):
    result = (1, 0, 0, 0)
    for _ in range(e):                 # plain repeated multiplication: e = 40, no cleverness
        result = f81_mul(result, x)
    return result


def poly_mod_zero(num, den):
    """True if the polynomial num (list, low degree first, over F3) is divisible by the monic den."""
    num = num[:]
    dd = len(den) - 1
    for k in range(len(num) - 1, dd - 1, -1):
        c = num[k] % 3
        if c:
            for i in range(dd + 1):
                num[k - dd + i] = (num[k - dd + i] - c * den[i]) % 3
    return all(v % 3 == 0 for v in num[:dd])


def check_field(problems):
    """t^4 + t - 1 has no root and no monic quadratic factor over F3, so it is irreducible."""
    f = [-1 % 3, 1, 0, 0, 1]           # -1 + t + t^4, low degree first
    for r in range(3):
        if sum(f[i] * r ** i for i in range(5)) % 3 == 0:
            problems.append("t^4+t-1 has the root %d over F3" % r)
    for a in range(3):
        for b in range(3):
            if poly_mod_zero(f, [b, a, 1]):    # t^2 + a t + b
                problems.append("t^4+t-1 is divisible by t^2+%d t+%d" % (a, b))
    t = (0, 1, 0, 0)
    if f81_mul(f81_mul(t, t), f81_mul(t, t)) != (1, 2, 0, 0):
        problems.append("own arithmetic: t^4 is not 1 + 2t")


def index_to_vec(i):
    return (i // 27, (i // 9) % 3, (i // 3) % 3, i % 3)


def own_norm_table(problems):
    """N(X) = X^40 for all 81 X; each value must lie in F3 (be a constant)."""
    table = []
    for i in range(81):
        p = f81_pow(index_to_vec(i), 40)
        if p[1] != 0 or p[2] != 0 or p[3] != 0:
            problems.append("X^40 is not a constant in F3 for index %d: %r" % (i, p))
            table.append(None)
        else:
            table.append(p[0])
    return table


# ---------------------------------------------------------------- circuit structure and evaluation

def is_f3_list(v, n):
    return isinstance(v, list) and len(v) == n and all(type(c) is int and 0 <= c <= 2 for c in v)


def check_structure(circ, problems):
    if not isinstance(circ, dict) or set(circ.keys()) != {"n", "gates", "out"} or type(circ.get("n")) is not int or circ["n"] != NIN:
        problems.append("the file must be an object with exactly the keys n (the integer 4), gates and out")
        return False
    gates, out = circ.get("gates"), circ.get("out")
    if not isinstance(gates, list) or len(gates) != NGATES:
        problems.append("exactly %d gates are required, found %s"
                        % (NGATES, len(gates) if isinstance(gates, list) else "none"))
        return False
    for j, g in enumerate(gates):
        if not isinstance(g, dict) or set(g.keys()) != {"inp", "prev", "const"}:
            problems.append("gate %d: keys must be exactly inp, prev, const" % j)
            return False
        if not is_f3_list(g["inp"], NIN):
            problems.append("gate %d: inp must be 4 coefficients in {0,1,2}" % j)
        if not is_f3_list(g["prev"], j):
            problems.append("gate %d: prev must have exactly %d coefficients in {0,1,2} "
                            "(it may read only the EARLIER gates 0..%d)" % (j, j, j - 1))
        if type(g["const"]) is not int or not 0 <= g["const"] <= 2:
            problems.append("gate %d: const must be in {0,1,2}" % j)
    if not isinstance(out, dict) or set(out.keys()) != {"inp", "prev", "const"}:
        problems.append("out: keys must be exactly inp, prev, const")
        return False
    if not is_f3_list(out["inp"], NIN):
        problems.append("out: inp must be 4 coefficients in {0,1,2}")
    elif any(out["inp"]):
        problems.append("out: inp must be all zeros (the output is affine in the gates only, as the README defines R)")
    if not is_f3_list(out["prev"], NGATES):
        problems.append("out: prev must have exactly %d coefficients in {0,1,2}" % NGATES)
    if type(out["const"]) is not int or not 0 <= out["const"] <= 2:
        problems.append("out: const must be in {0,1,2}")
    return not problems


def evaluate(circ, x):
    vals = []
    for g in circ["gates"]:
        u = g["const"] + sum(c * v for c, v in zip(g["inp"], x)) + sum(c * v for c, v in zip(g["prev"], vals))
        u %= 3
        vals.append((u * u) % 3)               # the gate is the SQUARE of the affine form
    o = circ["out"]                            # the output is NOT squared
    return (o["const"] + sum(c * v for c, v in zip(o["inp"], x)) + sum(c * v for c, v in zip(o["prev"], vals))) % 3


def _no_duplicate_keys(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise ValueError("duplicate key %r" % k)
        d[k] = v
    return d


def load_truth(model_path, problems):
    try:
        with open(model_path, "r", encoding="ascii") as fh:
            truth = json.load(fh, object_pairs_hook=_no_duplicate_keys)["truth"]
    except (OSError, ValueError, KeyError) as exc:
        problems.append("cannot read key \"truth\" of %s: %s" % (model_path, exc))
        return None
    if not (isinstance(truth, list) and len(truth) == 81 and all(type(v) is int and 0 <= v <= 2 for v in truth)):
        problems.append("\"truth\" is not a list of 81 values in {0,1,2}")
        return None
    return truth


def check_circuit(circ, own, truth):
    """Return a list of problems (empty = PASS) for one circuit against both targets."""
    problems = []
    if not check_structure(circ, problems):
        return problems
    for i in range(81):
        got = evaluate(circ, index_to_vec(i))
        if got != own[i]:
            problems.append("point %d %r: circuit gives %d, own X^40 gives %s" % (i, index_to_vec(i), got, own[i]))
        if truth is not None and got != truth[i]:
            problems.append("point %d %r: circuit gives %d, model_input.json truth gives %d"
                            % (i, index_to_vec(i), got, truth[i]))
    return problems


# ---------------------------------------------------------------- self test

def mutants(circ):
    """Yield (label, mutated circuit): every coefficient of every gate and of the output, +1 mod 3."""
    for j, g in enumerate(circ["gates"]):
        for key in ("inp", "prev"):
            for k in range(len(g[key])):
                m = copy.deepcopy(circ)
                m["gates"][j][key][k] = (m["gates"][j][key][k] + 1) % 3
                yield "gate %d %s[%d]" % (j, key, k), m
        m = copy.deepcopy(circ)
        m["gates"][j]["const"] = (m["gates"][j]["const"] + 1) % 3
        yield "gate %d const" % j, m
    o = circ["out"]
    for key in ("inp", "prev"):
        for k in range(len(o[key])):
            m = copy.deepcopy(circ)
            m["out"][key][k] = (m["out"][key][k] + 1) % 3
            yield "out %s[%d]" % (key, k), m
    m = copy.deepcopy(circ)
    m["out"]["const"] = (m["out"]["const"] + 1) % 3
    yield "out const", m


def selftest(circ, own, truth):
    ok = True
    base = check_circuit(circ, own, truth)
    print("selftest: unmutated circuit -> %s" % ("PASS" if not base else "FAIL"))
    if base:
        return False
    total = detected = 0
    undetected = []
    for label, m in mutants(circ):
        total += 1
        if check_circuit(m, own, truth):
            detected += 1
        else:
            undetected.append(label)
    print("mutants detected %d of %d" % (detected, total))
    if undetected:
        print("undetected (the mutated circuit still computes N): " + "; ".join(undetected))
    # structural negative controls
    short = copy.deepcopy(circ)
    short["gates"].pop()
    short["out"]["prev"].pop()
    forward = copy.deepcopy(circ)
    forward["gates"][0]["prev"] = [1]          # gate 0 gets a coefficient on a later gate (prev must be empty)
    wrongtruth = list(truth)
    wrongtruth[5] = (wrongtruth[5] + 1) % 3
    direct = copy.deepcopy(circ)
    direct["out"]["inp"][0] = 1                # the output reads an input directly: not allowed by the README's definition
    extra = copy.deepcopy(circ)
    extra["note"] = "x"                        # an extra top-level key
    controls = [
        ("7 gates instead of 8 is rejected", bool(check_circuit(short, own, truth))),
        ("a gate with a coefficient on a later gate is rejected", bool(check_circuit(forward, own, truth))),
        ("a coefficient 3 is rejected", bool(check_circuit(_set(circ, 3), own, truth))),
        ("an output that reads an input directly is rejected", bool(check_circuit(direct, own, truth))),
        ("an extra top-level key is rejected", bool(check_circuit(extra, own, truth))),
        ("a one-entry change of the truth table is noticed", bool(check_circuit(circ, own, wrongtruth))),
    ]
    for text, passed in controls:
        print("selftest control: %s -> %s" % (text, "ok" if passed else "NOT DETECTED"))
        ok = ok and passed
    # a mutant must exist that is detected, and the count must be sane
    ok = ok and total == sum(NIN + j + 1 for j in range(NGATES)) + NIN + NGATES + 1 and detected > 0
    return ok


def _set(circ, value):
    m = copy.deepcopy(circ)
    m["gates"][0]["const"] = value
    return m


# ---------------------------------------------------------------- main

def main(argv):
    args = [a for a in argv[1:] if not a.startswith("--")]
    run_selftest = "--selftest" in argv
    circuit_path = args[0] if len(args) > 0 else DEFAULT_CIRCUIT
    model_path = args[1] if len(args) > 1 else DEFAULT_MODEL

    problems = []
    check_field(problems)
    own = own_norm_table(problems)
    if problems:
        print("field/norm problems:")
        for p in problems:
            print("  " + p)
        print("RESULT: FAIL")
        return 1
    print("F81 = F3[t]/(t^4+t-1): irreducible, own arithmetic; X^40 is a constant in F3 for all 81 X")

    truth = load_truth(model_path, problems)
    if truth is None:
        for p in problems:
            print("  " + p)
        print("RESULT: FAIL")
        return 1
    if truth != own:
        diff = [i for i in range(81) if truth[i] != own[i]]
        print("TARGET DISAGREEMENT: own X^40 table and model_input.json truth differ at %d points: %r" % (len(diff), diff))
        print("RESULT: FAIL")
        return 1
    print("own X^40 table equals model_input.json \"truth\" at all 81 indices (index 27*a0+9*a1+3*a2+a3)")

    try:
        with open(circuit_path, "r", encoding="ascii") as fh:
            circ = json.load(fh, object_pairs_hook=_no_duplicate_keys)
    except (OSError, ValueError) as exc:
        print("cannot read circuit %s: %s" % (circuit_path, exc))
        print("RESULT: FAIL")
        return 1

    if run_selftest:
        good = selftest(circ, own, truth)
        print("RESULT: %s" % ("PASS" if good else "FAIL"))
        return 0 if good else 1

    problems = check_circuit(circ, own, truth)
    if problems:
        for p in problems[:20]:
            print("  " + p)
        print("%d problem(s)" % len(problems))
        print("RESULT: FAIL")
        return 1
    print("circuit: %d gates, each reads only the 4 inputs and earlier gates, coefficients in {0,1,2}" % NGATES)
    print("circuit equals X^40 and the model_input.json truth at all 81 points")
    print("RESULT: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
