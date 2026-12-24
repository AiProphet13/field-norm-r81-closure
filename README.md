# R(N81/3) = 8 (computer-assisted, not human-reviewed), only partly reproducible from this repository

> **Read this first.** The claim has two halves, an upper bound and a lower bound, and this repository lets you re-check only some of it. Whatever is marked "No" or "Only partly" below was run on the author's PC only and cannot be re-run from this repository.

### What you can and cannot reproduce from this repository
| # | part of the claim | reproducible here? |
|---|---|---|
| i | R <= 8: a circuit with 8 square gates computes N | **Yes.** `circuit8/` holds the circuit and a stand-alone checker (about 1 second). |
| ii | No circuit with 6 or fewer gates (R >= 7) | **No.** Premise 1 of `GLOBAL-PREMISES.md`: a search script of an earlier pack was re-run on the author's PC, plus written arguments. The script is not in this repository. |
| iii | No circuit with 7 gates | **Only partly.** The eight q2 banks (2,424 branches, 55,300 certificates) replay here (`replay/`). The other 674 classes (from earlier packs) and the class q1-0 were replayed on the author's PC only and are NOT reproducible from this repository. q1-0 rests on code from a chat transcript with open rigor gaps (`GLOBAL-PREMISES.md`, premise 6). |
| iv | So R(N81/3) = 8 | A computer-assisted claim that depends on rows ii and iii and on the premises in `GLOBAL-PREMISES.md` (among them the reduction to at most four first-layer forms and the partition into 683 classes). Not a Lean or other machine-checked proof; no outside human review yet. |

**Status:** computer-assisted exhaustive search. It is NOT a Lean or other machine-checked proof, and it has had no outside human review yet.

## What is claimed
For the field norm N(X) = X^40 on F81 = F3[t]/(t^4+t-1), seen as a function on the 81 points of F3^4, R(N81/3) is the least number of square gates (gate j computes u_j^2 over F3 with u_j affine in the inputs and the earlier gates; the output is affine in the gates) that compute N.
The claim is R(N81/3) = 8: a circuit with 8 gates exists (checked here, `circuit8/`), and no circuit with 7 gates exists (only partly reproducible here, see the table above). The 7-gate exclusion is organised by 683 classes of "first-layer form banks" (orbits of the 320 symmetries of N). 674 classes come from earlier packs, class q1-0 from a separate route, and the eight q2 banks (q2-0-1, -3, -4, -5, -6, -10, -28, -30) from the work replayed in this repository. All 683 were replayed on the author's PC. The result holds under the premises listed in `GLOBAL-PREMISES.md` (notably R >= 7 and the reduction to at most four first-layer forms).

## The q2 part (what this repository replays)
* The eight q2 banks have 303 branches each, 2,424 in total, closed with 55,300 certificates; a separately written auditor re-derives every certificate (0 missing, 0 extra).
* 2,304 independent branches: **2,294** are excluded at the 36-point level; **10** (q2-0-10 two, q2-0-30 eight) only at the 81-point level, by the program `lift81q2` and, independently, by a second program `second81` (not part of this repository).
* 120 dependent branches: the third gate is redundant on a slice where the norm needs at least 5 squares ("tight"); two separately written programs agree on all 72 bank-slice cells. The thinnest one, q2-0-10|010010, rests on one flag (q2-0-10 at slice 00).
* 296 plain branches are q3 circuits and belong to the q3 ledger.
* Every one of the 6,708 tight records is excluded: 4,812 at the 36-point level, 1,896 at the 81-point level (all nine variants each, 0 survivors in 17,064 rows). Every independent branch has at least 12 certificates; the 120 dependent branches have 1 to 5 (they are closed by tightness, not by records).
* The earlier pack's 81-point stage ("mask 8") only covers the plain 3-form case and falsely excludes real q2 circuits (32 of 32 planted ones), so it was replaced by `lift81q2`.

## Limits (plain words)
* Not machine-checked. The programs are C++ written by AI agents. The shared core (row reduction, graph expansion, binary sieve, face and lift code) is also used by the earlier q3 closure and has no second implementation written from scratch for the 36-point face stage; a bug there would hit both.
* The 674 earlier classes and q1-0 are taken from earlier replays. The written arguments that no circuit has five or more first-layer forms, and the partition into 683 classes, were read, not re-proved (`GLOBAL-PREMISES.md` lists ten premises and their status). q1-0 has open gaps.
* The 48 redundant dependent tuples (6 per bank) are closed only by R >= 7.
* The replay compares its results with stored results made by the same pipeline: it shows reproducibility from the raw inputs, not correctness of the shared code.
* `lift81q2` and the face program do not check that their two input files belong together (the replay builds them itself; the pairing was audited separately, 1,437 of 1,437 folders equal).
* No outside human review, no Lean, no comparison with other people's q2 files, novelty against the literature not checked.

## What is in this repository
| path | what |
|---|---|
| `README.md`, `PLAN.md`, `GLOBAL-PREMISES.md`, `REPLAY.md` | the claim, the argument and case counts, the premises, how to replay |
| `circuit8/` | the 8-gate circuit (`norm8_circuit.json`), its stand-alone checker (`check_circuit8.py`, `--selftest`) and a short README: shows R <= 8 only |
| `replay/` | the clean-room replay: `inputs/` (raw inputs), `src/` (6 C++ programs), `scripts/` (the worker scripts), `replay_all.py`, `run_folders.py`, `MANIFEST.sha256`, `REPLAY_RESULT.md`, `HARDENING.diff`, `make_package.py` (lab helper, not needed to replay) |
| `stored/` | the stored results the replay compares with (same relative layout as the lab project: `shared/`, `work/...`); `stored/MANIFEST.sha256` pins them |

The documents also mention `work/<name>/REPORT.md`, `shared/GAPS.md` and `logs/`: those are in the full lab package (530 files, worker reports and logs), which is not part of this repository.

## Check the 8-gate circuit (R <= 8)
Python 3 standard library only, no network; about 1 second. Run from the repository root:
```
python circuit8/check_circuit8.py              # last line: RESULT: PASS
python circuit8/check_circuit8.py --selftest   # prints "mutants detected 80 of 81", last line: RESULT: PASS
```
This checks only the upper bound; see `circuit8/README.md`.

## Replay (the q2 banks)
Needs Python 3.12 with numpy and g++ (static linking). No network, nothing else.
```
python replay/replay_all.py OUT_DIR --stored stored --workers 4
```
`OUT_DIR` must be new and empty; the replay writes only there. It rebuilds every number from `replay/inputs` and compares with `stored/`: 44 checks, about 15 to 30 minutes. See `REPLAY.md` for the stages.

## Differences from the lab package
* `circuit8/` is new in this repository: the circuit was built by a lab tool and converted into the format of `circuit8/check_circuit8.py`, a checker written for this repository. It is not part of the 44-check replay and is not listed in either MANIFEST.sha256.
* Path constants in the scripts were replaced by placeholders (`C:/LAB/SCRATCH`, `C:/LAB/CLOSURE`); `replay_all.py` maps them to the output folder while staging, exactly as before.
* `replay/src/lift81q2.cpp` and `replay/src/q2_reuse_face.cpp`: the `assert(insert_rref(...))` calls (13 and 3) are now `MUST(...)`, so a `-DNDEBUG` build cannot silently skip a basis insertion; `lift81q2` prints `EXCLUDED_81_PARTIAL` when fewer than nine variants were run. Nothing else changed (`replay/HARDENING.diff`). `q2_reuse_face.cpp` is therefore no longer byte-equal to the earlier pack's file.
* `replay/MANIFEST.sha256` was regenerated for these files.
* `stored/shared/final_ledger.json` differs from the lab copy only in `meta.evidence` (local paths replaced by `C:/LAB/CLOSURE`); the other 20 stored files are byte for byte the lab files. `stored/MANIFEST.sha256` pins all 21 (the replay does not check it; run `sha256sum -c MANIFEST.sha256` inside `stored/`).
* `EXCLUDED_81_PARTIAL` is printed when fewer than nine variants were run; it counts the variants run, not distinct ones (`--variants 0,0,0,0,0,0,0,0,0` still prints `EXCLUDED_81`). The replay never uses `--variants`.

## Replay result on this copy
Clean-room replay of this exact copy (scrubbed paths, hardened sources) on 2026-12-23: **44 PASS, 0 DIFF, 0 NOT_CHECKED**, about 21 minutes on 6 workers. Stage wall times (s): {"0 setup+build": 3.9, "1 tightness": 281.2, "2 independent pipeline": 229.9, "3 lift81q2 real": 82.5, "4 dependent branches": 0.7, "5 ledger": 150.9, "6 controls": 483.5}. Details: `replay/REPLAY_RESULT.md`.
