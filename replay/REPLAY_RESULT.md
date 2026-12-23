# REPLAY_RESULT (clean-room replay of the q2 closure, published copy, 2026-12-23)

Run folder: `<OUT_DIR>`
Stored results compared: <REPO>/stored

Wall time per stage (s): {"0 setup+build": 3.9, "1 tightness": 281.2, "2 independent pipeline": 229.9, "3 lift81q2 real": 82.5, "4 dependent branches": 0.7, "5 ledger": 150.9, "6 controls": 483.5}

| stage | check | result | detail |
|---|---|---|---|
| 0 | sha256 of inputs/src/scripts vs MANIFEST | PASS | mismatches=0 |
| 0 | truth table: model_input.json truth == first line of _q4_input.txt (81 values) | PASS | banks q2=8 |
| 0 | staged scripts have no remaining absolute original path | PASS | 0 lines (docstrings/comments) e.g. [] |
| 0 | g++ -O2 -std=c++17 -static -include cassert (6 programs) | PASS | {'tight_a': 0, 'tight_b': 0, 'cls': 0, 'q2_reuse_face': 0, 'lift81q2': 0, 'q3_terminal_binary': 0} |
| 1 | targets.txt (89 lines: 72 bank x slice + 17 controls) byte-equal to stored | PASS | lines=89 |
| 1 | tight_a x3 + tight_b x2 return codes | PASS | [(0, 280.9), (0, 253.1), (0, 132.3), (0, 71.0), (0, 51.2)] |
| 1 | tight_b agrees with tight_a on all cells (cross_check_B "verified") | PASS | verified=True n_B=89 |
| 1 | total_tight = 68 of 72, every bank has >=2 tight slices | PASS | total_tight=68 |
| 1 | tight_slices.json: cost5 table (72 cells), per-bank tight slices, 17 controls == stored | PASS | differing keys=[] |
| 1 | tight_b results of the stored 12 targets reproduced (mine has all 89) | PASS |  |
| 2 | cls: 536 orbits, class 3 = 76, class 4 = 460 | PASS | {'3': 76, '4': 460} |
| 2 | cls_out.txt == stored cls_out_real.txt | PASS |  |
| 2 | variants.csv rows 7776; EXCL_H36 4812 / H36_HIT 1896 / NONTIGHT 1068 | PASS | {'EXCL_H36': 4812, 'NONTIGHT': 1068, 'H36_HIT': 1896} |
| 2 | hash of the sorted (rec,status) list == stored | PASS | 2eb86fd77cc8d296 vs 2eb86fd77cc8d296 |
| 2 | variants.csv whole file byte-equal to stored | PASS | sha cde2d66cda97 vs cde2d66cda97 |
| 2 | indep_cases.json: counts + all 288x8 case verdicts == stored | PASS | {'EXCLUDED_H36': 93, 'EXCLUDED_MULTISLICE': 177, 'SURVIVOR': 17, 'NO_TIGHT_VARIANT': 1} |
| 3 | lift81q2: 6,708 records (4,812 dead at H36 + 1,896 H36_HIT), 1,896 x 9 = 17,064 EXCLUDED_81, 0 HIT_81, 0 NO_CLAIM | PASS | recs=6708 {'H36_HIT': 1896, 'EXCLUDED_36': 4812} rows=60372 {'EXCLUDED_81': 17064, 'EXCLUDED_36': 43308} problems=0 |
| 3 | lift81_all.csv real rows (all columns but seconds, sorted) == stored | PASS | n=60372 vs 60372 |
| 3 | stage-2 status of every lift record == lift81q2 own H36 pass (EXCL_H36 dies, H36_HIT reaches 81) | PASS | mismatches=0 |
| 4 | check_truth.py: truth[] == x^40 in F3[t]/(t^4+t-1), 0 mismatches of 81 | PASS | mismatches 0 of 81; values [0, 1, 2] / t^81==t True t^9==t False t^3==t False |
| 4 | dep_audit own 72 targets == tight targets.txt rows 1-72 | PASS |  |
| 4 | dep_audit_raw.json (16 spaces per bank, redundancy table) == stored | PASS |  |
| 4 | depaudit.json (tight_b all-72 + dep cover, from MY stage-1 outputs) == stored, except the key comparison_with_arch_and_dep (added later by compare_dep.py) | PASS | differing keys=[] |
| 4 | dep_cover: every one of the 15 non-plain dependent branches of all 8 banks has a tight slice where g3 is affine | PASS | covered=True |
| 4 | dep_slices_result.json == stored | PASS |  |
| 4 | dep_cover_result.json == stored | PASS |  |
| 5 | step12: 340 branches per bank (36 plain indep + 1 plain dep + 288 indep non-plain + 15 dep non-plain), matches arch | PASS |  |
| 5 | final_ledger.json (built from MY variants.csv, lift81_all.csv, tight_slices.json) == stored (meta.evidence holds the absolute paths of each run, same keys) | PASS | differing keys=[] |
| 5 | audit_ledger.py --selftest: all_closed, 0 uncovered (8 of 8 banks CLOSED), derived certificates == ledger | PASS | totals={"branches_nonplain": 2424, "ledger_certs_not_rederived": 0, "derived_certs_not_in_ledger": 0, "uncovered_ledger": 0, "uncovered_derived": 0, "ledger_missing_branch": 0, "ledger_total_certs": 55300, " |
| 5 | audit_report.json == stored (55,300 certificates) | PASS | differing keys=[] |
| 5 | teeth_results.json (8 planted-fault tests of the auditor) == stored | PASS | differing keys=[] |
| 5 | step12_report.json == stored | PASS |  |
| 5 | branches.json == stored | PASS |  |
| 5 | record_map.csv byte-equal to stored | PASS |  |
| 5 | ledger bank verdicts CLOSED (expect 8) | PASS | n_closed=8 keys=['meta', 'banks', 'branches'] |
| 6 | run_controls.py (seed 1000, 4 per variant, 4 mutants): 36 valid, 27 rejected, 36/36 own variant HIT_81, 144/144 mutants EXCLUDED_81 | PASS | (36, 27, 36, 36, 144, 144) |
| 6 | prepctl.py seed 20261222: 64 planted controls (bank, c1, c2, labels, record lists) == stored ctl_meta.json | PASS |  |
| 6 | cls on the control orbits: class counts == stored cls_out_ctl.txt | PASS | {'3': 216, '4': 977} |
| 6 | indep controls: 64 x 27 records, 0 excluded at S24/H36 (a planted circuit is never excluded) | PASS | {'NONTIGHT': 554, 'H36_HIT': 1174, 'EXCL_H36': 0, 'EXCL_S24': 0} |
| 6 | lift81q2 on control records: every H36_HIT control record has exactly ONE HIT_81 variant (no false exclusion, no multi-hit), 1,174 records | PASS | n_hit dist={1: 1174} problems=0 |
| 6 | ctl_truth_variants.csv (1,174 control records and the variant each hits) byte-equal to stored | PASS | rows=1174 |
| 6 | lift81_all.csv ctl rows (all columns but seconds) == stored | PASS | n=10566 vs 10566 |
| 6 | step3_controls.py: (record, variant) -> branch map gives the planted variant on 1,174 of 1,174 control records, 0 bad frames | PASS | {'records': 1174, 'match': 1174, 'frame_bad': 0, 'mismatch_n': 0} |
| 6 | step3_controls.json == stored | PASS | [] |

Totals: {'PASS': 44}

## Notes on this run (published copy)
- Run once, end to end, in a new empty folder: `python replay/replay_all.py OUT_DIR --stored stored --workers 6`, Python 3.12 + numpy, g++ (MSYS2) with `-O2 -std=c++17 -static -include cassert`. About 21 minutes on 6 workers.
- The sources are the published ones: `lift81q2.cpp` and `q2_reuse_face.cpp` hardened (`MUST` instead of side-effect asserts, `EXCLUDED_81_PARTIAL`), scripts with placeholder paths. Stage 0 checked every file of `inputs/`, `src/` and `scripts/` against `replay/MANIFEST.sha256` (0 mismatches).
- Compared with `stored/` of this repository. Those are results of the same pipeline: a PASS shows reproducibility from the raw inputs, not correctness of the shared code (row reduction, expansion, binary sieve, face and lift code have no second implementation in this package).
- Not replayed here: the mutation tests, the planted end-to-end circuits and the second 81-point program of the lab package (independent checks of other workers); the per-control lines of `run_controls.py` (only the summary counts 36/27/36/36/144/144 are compared). The replay always runs all nine variants and requires `variants_run=9`.
