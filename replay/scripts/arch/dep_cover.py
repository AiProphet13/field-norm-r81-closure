"""dep_cover.py - combine the tight worker's verified per-slice tightness (shared/tight_slices.json) with the
affine-slice sets of the 15 non-plain dependent branches (dep_slices_result.json): is every dependent branch of every
bank covered by a tight slice on which its g3 is affine (closed by cost5>=5 alone)?"""
import json

B = "C:/LAB/CLOSURE/"
t = json.load(open(B + "shared/tight_slices.json"))
dep = json.load(open(B + "work/arch/dep_slices_result.json"))
nonplain = [x for x in dep["table"] if not x["plain"]]
assert len(nonplain) == 15
out = {}
for bank, info in t["banks"].items():
    tight = {int(s[0]) * 3 + int(s[1]) for s in info["tight_slices"]}
    unc = []
    for i, br in enumerate(nonplain):
        aff = set(br["affine_slices"])
        if not (aff & tight):
            unc.append({"branch_index": i, "tuple": br["tuples"][0], "affine_slices": sorted(aff)})
    out[bank] = {"n_tight": len(tight), "tight_slice_index": sorted(tight), "uncovered_dependent_branches": unc,
                 "all_15_dependent_covered": len(unc) == 0}
    print(bank, out[bank]["n_tight"], "covered" if not unc else "UNCOVERED %d" % len(unc))
with open(B + "work/arch/dep_cover_result.json", "w", newline="\n") as f:
    json.dump({"slice_index": "3*s0+s1", "banks": out,
               "all_banks_all_15_covered": all(v["all_15_dependent_covered"] for v in out.values())}, f, indent=1)
print("ALL", all(v["all_15_dependent_covered"] for v in out.values()))
