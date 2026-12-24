# REPLAY: rebuild every number of the q2 closure from the raw inputs (lab, 2026-12-22)

Result of the clean run on this published copy: `replay/REPLAY_RESULT.md` (PASS / DIFF per check). Package: `replay/` (about 0.3 MB, no .exe) plus `stored/` (the stored results the replay compares with).

## What you need
Python 3.12 + numpy, and g++ (MSYS2 / MinGW, `-static`; dynamically linked g++ exes crash on this PC). Nothing else: no network, no installs.
The package reads ONLY `replay/inputs`, `replay/src`, `replay/scripts`. It writes ONLY under the output folder you give it (use a new, empty folder).

## Raw inputs (replay/inputs, sha256 in `replay/MANIFEST.sha256`)
- `model_input.json` (d90faedc...): the Q3 pack's file. `truth` = the 81 values of N(X)=X^40 (index 27*x0+9*x1+3*x2+x3) and the 683 bank-orbit records; the 8 q2 banks (q=2) are used.
- `_q4_input.txt` (07d9de6d...): the GPT Q4 input; its first line is the same truth table (checked equal in stage 0). Stage 4 re-derives the truth table as x^40 in F3[t]/(t^4+t-1) (`check_truth.py`).
Not read from anywhere else: no scratch outputs of the workers, no stage-1/2 files.

## One command
```
python replay_all.py OUTDIR --stored ../stored   # all stages 0..6, compared with the stored results
python replay_all.py OUTDIR --stages 0,1,2       # a subset (stage 0 always runs first when OUTDIR is new)
  optional: --runner CAPRUN.PY   (wrap every heavy command in a memory/time-capped runner: CAPRUN.PY CWD MEM_GIB TIME_S LABEL OUTDIR -- CMD...)
            --stored STORED_DIR (use `stored/` of this repository, read only, used only for the PASS/DIFF comparisons; without it every comparison is NOT_CHECKED)
            --workers 2          (heavy processes at a time, default 2)
```
The ONE config block is at the top of `replay_all.py` (`CONFIG`, `ORIG_*`, `STORED_FILES`). The original worker scripts are shipped byte for byte
in `replay/scripts/<folder>/`; when staging, `replay_all.py` copies them to `OUTDIR/proj/work/<folder>/` and replaces the absolute path constants of the original
machine (the Q3 pack folder, the worker scratch folders, the project folder) by `OUTDIR/inputs`, `OUTDIR/scr/...`, `OUTDIR/proj` (plain string replacement, listed in `stage_script`).
Scratch layout in OUTDIR: `inputs/`, `bin/` (the 6 programs), `proj/` (shared/, work/<folder>/ with the same relative layout as the project), `scr/indep/{real,ctl}` (orbit folders), `scr/run81`, `results/`, `logs/`.

## Build commands (stage 0; also what `replay_all.py` runs)
```
g++ -O2 -std=c++17 -static -include cassert -o bin/X.exe src/X.cpp      X = tight_a tight_b cls q2_reuse_face lift81q2 q3_terminal_binary
```
`-include cassert` is needed (some sources use assert without the include). The sources are copies of the lab programs: tight_a/tight_b, cls, q2_reuse_face, lift81q2, q3_terminal_binary. In this published copy `lift81q2.cpp` and `q2_reuse_face.cpp` are hardened (13 and 3 `assert(insert_rref(...))` became `MUST(...)`; `lift81q2` prints `EXCLUDED_81_PARTIAL` for fewer than nine variants): see `replay/HARDENING.diff`. `q2_reuse_face.cpp` is therefore no longer byte-equal to the earlier pack's file.

## Stages and what is compared
| stage | what is recomputed | compared with |
|---|---|---|
| 0 | sha256 of inputs/src/scripts; truth table equality; build 6 programs | MANIFEST |
| 1 | `gen_targets.py` (72 bank x slice targets on the 36-point slices + 17 controls); `tight_a` (RREF graph, 37 / 3,282 / 850,857 spaces, binary-coset final step) in 3 runs; `tight_b` (independent generator-order implementation) on ALL 89 targets in 2 runs; `make_json.py` | `targets.txt` bytes; `shared/tight_slices.json`: cost5 table (68 of 72 tight), per-bank tight slices, 17 controls; tight_b agrees with tight_a on 89 of 89 |
| 2 | `prep.py` (7,776 records = 8 banks x 9 slices x 36 labels x 3 t2, canonical orbit keys, 536 orbits); `cls.exe` (class 3 / 4 / 5 per orbit, writes the viable-V2 id files; run in two halves); `faceprep.py`; `q2_reuse_face.exe` in each of the 460 class-4 folders; `assemble.py` | `cls_out_real.txt`; `variants.csv` (4,812 EXCL_H36 / 1,896 H36_HIT / 1,068 NONTIGHT, whole-file bytes and the hash of the sorted (rec,status) list); the 288 x 8 case verdicts of `indep_cases.json` |
| 3 | `lift81q2.exe` (all nine variants) in each of the 460 real folders (its own H36 pass + 81-point lift); parse to `lift81_all.csv` | all real rows (all columns but seconds); 1,896 x 9 = 17,064 EXCLUDED_81, 0 HIT_81, 0 NO_CLAIM; stage-2 status of every record vs lift81q2's own H36 pass |
| 4 | `dep_audit.py` (16 dependent spaces per bank, exact redundancy table), `check_truth.py`, `finalize.py` (uses the tight_b results of stage 1), `dep_slices.py`, `dep_cover.py` (uses the tight_slices.json of stage 1) | `dep_audit_raw.json`, `depaudit.json`, `dep_slices_result.json`, `dep_cover_result.json`; all 15 non-plain dependent branches of all 8 banks covered by a tight affine slice |
| 5 | `step12.py` (340 branches per bank), `build_ledger.py` (from MY variants.csv, lift81_all.csv, tight_slices.json), `audit_ledger.py --selftest` | `final_ledger.json`, `audit_report.json` (8 of 8 CLOSED, 55,300 certificates), `teeth_results.json`, `step12_report.json`, `branches.json`, `record_map.csv` |
| 6 | `run_controls.py` (seed 1000, 4 per variant, 4 mutants) with `q3_terminal_binary.exe` + `lift81q2.exe`; the 64 independent planted controls (`prepctl.py` 64 20261222; the seed was found by prefix match against the stored `ctl_meta.json`) through cls / face / lift81q2; `step3_controls.py` | 36 / 36 own variant HIT_81 and 144 / 144 mutants excluded; 1,174 control records each with exactly one HIT_81; `ctl_meta.json`, `ctl_truth_variants.csv`, step3 1,174 of 1,174 |

## Time on this PC (8 cores shared, 2 workers, capped runner)
See the stage wall times in `replay/REPLAY_RESULT.md`. No stage is near the 40 minute limit.

## What this replay does NOT establish (read with GLOBAL-PREMISES.md)
- Scope: this replay covers only the eight q2 banks of the 7-gate exclusion. It does not cover R >= 7, the other 674 classes, the class q1-0, or the upper bound R <= 8 (the 8-gate circuit is checked separately, by `circuit8/check_circuit8.py`; see the table at the top of `README.md`).
- Shared code: the pipeline (common.py chart, `cls.cpp`, `tight_a`/`tight_b`, `lift81q2`, `q2_reuse_face`) and the auditor's group code are one family; a replay repeats them, it does not independently re-derive them. Independent cross-checks live elsewhere (h36x exact 36-point engine, e2e planted circuits, review81 mutants).
- Soundness is only as strong as the programs' own code: the replay cannot catch a flaw in lift81q2's logic that is the same on every run (its 25-mutant test and the planted controls are what speak for it).
- Known hazards of the programs: `q3_terminal_v2_ids.txt` is not validated against the target in lift81q2 (still open; the replay builds the pairs itself and the pairing was audited separately). The 13 + 3 side-effect `assert()` calls and the `--variants` subset verdict were fixed in this published copy (`MUST`, `EXCLUDED_81_PARTIAL`); this replay runs all nine variants and requires `variants_run=9`.
- Premises outside the code (R >= 7, reduction to q <= 4, orbit counts 683) are `work/premises` / GLOBAL-PREMISES.md, not part of this replay.
- A program that stops on an assert (exit code 3221226505) gives NO CLAIM: `run_folders.py` reports rc per folder, the parsers turn a missing verdict into NO_CLAIM, and a stage stops with DIFF.

## Published copy
The path constants of the lab machine in `replay_all.py` and `scripts/` are placeholders here (`C:/LAB/SCRATCH`, `C:/LAB/CLOSURE`); staging maps them to the output folder as described above. `MANIFEST.sha256` was regenerated for the patched files. The lab documents mention `work/` and `shared/` files of the full lab package; only the files the replay compares with are in `stored/`.
