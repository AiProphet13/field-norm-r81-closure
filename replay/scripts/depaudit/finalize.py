"""depaudit finalize: combine dep_audit_raw.json (steps 1-2), tight_b all-72 results (step 3), write shared/depaudit.json.
Also a second, independent test of 'u^2 redundant on D_s': u^2 depends only on (y0,y1); on the 2x2 grid {a,a'}x{b,b'}
a function f lies in span(1,y0,y1) iff the mixed difference f(a,b)-f(a',b)-f(a,b')+f(a',b') == 0 (mod 3).
usage: finalize.py rawjson outjson tb_stdout1 tb_stdout2 ...
"""
import json, re, sys

raw = json.load(open(sys.argv[1]))
OUT = sys.argv[2]
files = sys.argv[3:]
TS = json.load(open("C:/LAB/CLOSURE/shared/tight_slices.json"))
tb = {}
nodes = {}
for f in files:
    for line in open(f, encoding="utf-8", errors="replace"):
        m = re.match(r"RESULT (\S+) mincost=(\d+) hits_final_by_level=([\d,]+)", line)
        if m:
            assert m.group(1) not in tb, "duplicate " + m.group(1)
            tb[m.group(1)] = (int(m.group(2)), m.group(3))
        m = re.match(r"NODES (level\d)=(\d+)", line)
        if m:
            nodes.setdefault(f, []).append((m.group(1), int(m.group(2))))
print("results", len(tb), "node lines", nodes)

banks = list(raw.keys())
slices = ["%d%d" % (a, b) for a in range(3) for b in range(3)]
# my own tight table from tight_b
mytight = {}
agree = {}
dis = []
for b in banks:
    mytight[b] = {}
    for s in slices:
        lab = "%s@%s" % (b, s)
        mc, hits = tb[lab]
        mytight[b][s] = (mc >= 5)
        a_val = TS["cost5_table_A"][b][s]
        a_tight = a_val.startswith(">=5")
        agree[lab] = {"tight_b_mincost": mc, "tight_b_tight": mc >= 5, "stage1_tight": a_tight, "stage1_cell": a_val, "agree": (mc >= 5) == a_tight}
        if (mc >= 5) != a_tight:
            dis.append(lab)
        if not a_tight:
            # exact cost 4 claimed
            agree[lab]["exact4_agree"] = (mc == 4)
# controls
ctrl = {}
ctrlA = TS["controls_A"]
for lab, (mc, hits) in tb.items():
    if lab.startswith("CTRL"):
        ctrl[lab] = {"tight_b_mincost": mc, "hits": hits, "A_mincost": ctrlA.get(lab, {}).get("mincost"), "agree": ctrlA.get(lab, {}).get("mincost") == mc if lab in ctrlA else None}
# independent redundancy test via mixed difference
def f_u2(t, y0, y1):
    a0, a1, c1, c2 = t
    u = (a0 * y0 + a1 * y1 + c1 * y0 * y0 + c2 * y1 * y1) % 3
    return (u * u) % 3

mix_ok = True
result = {"tight_b_cell_by_cell": agree, "controls_tight_b": ctrl, "disagreements_vs_stage1_tight_table": dis, "banks": {}}
all_have = True
for b in banks:
    rb = raw[b]
    res_b = {"n_spaces": rb["n_spaces"], "n_plain": rb["n_plain"], "n_nonplain": rb["n_nonplain"], "spaces": []}
    for c in rb["classes"]:
        if c["plain"]:
            res_b["spaces"].append({"plain": True, "rep": c["rep"], "members": c["members"]})
            continue
        red = set(c["redundant_on_slices"])
        # independent mixed-difference test for every member
        red2 = None
        for t in c["members"]:
            r2 = set()
            for s0 in range(3):
                for s1 in range(3):
                    a, a2 = [v for v in range(3) if v != s0]
                    bb, b2 = [v for v in range(3) if v != s1]
                    md = (f_u2(t, a, bb) - f_u2(t, a2, bb) - f_u2(t, a, b2) + f_u2(t, a2, b2)) % 3
                    if md == 0:
                        r2.add("%d%d" % (s0, s1))
            if red2 is None:
                red2 = r2
            assert red2 == r2
        if red2 != red:
            mix_ok = False
        tight_red = sorted(s for s in red if mytight[b][s])
        tight_red_stage1 = sorted(s for s in red if TS["banks"][b]["tight_slices"] and s in TS["banks"][b]["tight_slices"])
        ok = len(tight_red) > 0
        all_have &= ok
        res_b["spaces"].append({"plain": False, "rep": c["rep"], "members": c["members"], "redundant_slices": sorted(red),
                                "redundant_slices_mixed_difference_check": sorted(red2), "redundant_and_tight_own": tight_red,
                                "redundant_and_tight_stage1": tight_red_stage1, "chosen_tight_slice": tight_red[0] if tight_red else None,
                                "has_tight_redundant_slice": ok})
    result["banks"][b] = res_b
result["every_nonplain_space_has_tight_redundant_slice"] = bool(all_have)
result["mixed_difference_check_agrees_everywhere"] = bool(mix_ok)
result["n_tight_cells_own"] = sum(1 for b in banks for s in slices if mytight[b][s])
result["tight_own_table"] = {b: sorted(s for s in slices if mytight[b][s]) for b in banks}
result["n_nonplain_spaces_total"] = sum(res["n_nonplain"] for res in result["banks"].values())
result["min_tight_redundant_slices_per_space"] = min(len(sp["redundant_and_tight_own"]) for res in result["banks"].values() for sp in res["spaces"] if not sp["plain"])
# which spaces rest on exactly one tight slice
single = []
for b, res in result["banks"].items():
    for sp in res["spaces"]:
        if not sp["plain"] and len(sp["redundant_and_tight_own"]) == 1:
            single.append({"bank": b, "rep": sp["rep"], "slice": sp["redundant_and_tight_own"][0]})
result["spaces_resting_on_a_single_tight_slice"] = single
json.dump(result, open(OUT, "w", newline="\n"), indent=1)
print("disagreements", dis, "controls", {k: v["tight_b_mincost"] for k, v in ctrl.items()})
print("all nonplain spaces have a tight redundant slice:", all_have, "mixed-diff agrees:", mix_ok, "n tight own", result["n_tight_cells_own"])
print("single-slice spaces", single)
print("min tight-red slices per space", result["min_tight_redundant_slices_per_space"])
