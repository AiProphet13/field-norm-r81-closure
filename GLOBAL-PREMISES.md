# What "R(N81/3) = 8 (computer-assisted, no Lean)" rests on (worker "premises", 2026-12-22 evening)

SNAPSHOT NOTE FOR THIS REPOSITORY: this is the lab's premises note as written around the q2 rebuild. It mentions folders and files of the lab package that are not in this repository (CH/..., work/premises/, scratchpad paths), and its '9 open' status line is closed by this repository only for the eight q2 banks (the other classes are premises taken from earlier packs). The 8-gate circuit mentioned under premise 7 and item (10b) is now in this repository (`circuit8/`) with a stand-alone checker; the lab script `verify_tower8_independent.py` named there is not.

Lab Eden. Nothing here is published or promoted. This file lists every premise of the final statement, how each was
checked on this PC, and what is only read from text. UPDATE 23:40 (lead): this file was written by the premises worker while the q2 rebuild was still running;
premise 9 below has been replaced by its final status (the ledger closes all 8 q2 banks; the skeptic panel found no hole). Everything else is unchanged.

Status words: REPLAYED_HERE (code run on this PC, result compared), TAKEN_FROM_PACK_TEXT (written argument in a pack or in
my reading, no code or code not run), TAKEN_FROM_CHAT_ONLY (only in the chat text), NOT_CHECKED.
Paths: PK = `C:/LAB/PACKS` (packs byte for byte, 506 files);
CH = `.../EDEN-NORM-CLOSURE-FROM-CHAT-2026-12-22`; Q2 = this folder. My scratch copy of the packs: `scratchpad/q2build2/premises/work`.
My scripts and outputs (all re-runnable): `Q2/work/premises/`.

## 0. Ledger recomputed (task item 1)

`ledger_check.py` (run from a copy, `python -I -B`): last line `LEDGER OK: 196 + 272 + 142 + 6 + 58 = 674 = 674; 9 open`
(REPLAYED_HERE). The five exclusion lists are pairwise disjoint subsets of the 683 manifest ids. My own split by q and pack
(`work/premises/ledger_by_q.py`, from the packs' own lists; weight = number of unordered banks):

| q | classes | weight | closed by | open |
|---|---:|---:|---|---|
| 1 | 1 | 40 | nothing in the packs; q1-0 closed from Gemini's chat code (premise 6) | q1-0 |
| 2 | 8 | 780 | nothing in the packs | q2-0-1,3,4,5,6,10,28,30 |
| 3 | 69 | 9880 | pack 1: 5 (w 520); pack 4: 6 (w 880); pack 5: 58 (w 8480) | none |
| 4 | 605 | 91390 | pack 1: 191 (w 28210 = 3 dependent + 182 no terminal span + 6 tight completions); pack 2: 272 (w 41940); pack 3: 142 (w 21240) | none |
| all | 683 | 102090 | 674 (w 101270) | 9 (w 820) |

- 1+8+69+605 = 683 and 40+780+9880+91390 = 102090 are the manifest's own counts AND my independent orbit computation (premise 3).
- The collinear q3 classes (linear_rank 2, weight 520 = 130 lines x C(4,3)): `q3-0-1-2` (160), `q3-0-4-5` (80), `q3-0-4-6` (160),
  `q3-0-5-6` (80), `q3-0-28-29` (40). I recomputed their rank from the form lists (rank 2 for exactly these five). They are
  closed by pack 1 (`norm-seven-coverage`, `f4_norm_seven_q3_tight_decider.py/.json/.log`, status EXCLUDED, reason
  all_tight_opposite_slices). Pack 1 text: four fail at the first extension, one reaches gate 7 without containing N.
  They are inside the 674 (69 q3 + 605 q4 = 674) and so inside the 675 replayed here (674 + q1-0). The other 64 q3 classes are
  rank 3: 6 by pack 4 (pilot), 58 by pack 5.
- No q2 or q1 id appears in any of the five exclusion lists (pack 2 and 3 lists are all q4, pack 4 and 5 all q3, pack 1 only q3/q4).
  So nothing is double counted, and the open set is exactly q1-0 + the eight q2 banks.
- The q2 "plain" branches (third gate squares a linear form) are circuits with three first-layer forms: independent third form =
  a rank-3 q3 class (64 closed by packs 4/5), dependent third form (f0 +- f1) = one of the 5 collinear classes above (pack 1).

## Premises, numbered

**1. R >= 7 (no circuit with 6 or fewer gates). Packs: `six-square-exclusion` + `norm-seven-coverage`.**
- Code part, REPLAYED_HERE: `f4_norm_locked_six_bitset.py` run again by me (39 s, 0.2 GiB): EXCLUDED, layer counts 1,117,2106,6597,3888,0,
  JSON equal to the pack's (seconds ignored). Same result by `f4_norm_locked_six_fast.py` in the earlier R81 replay.
- The 69 terminal 5-gate spaces: REPLAYED_HERE and no longer only "taken from the shipped file". I regenerated the flag tree with the
  pack's `r3_five_tree.py` (1.5 s; stage counts 2, 14/13, 313/261 equal the pack JSON; its internal `ck` assertions pass), then ran
  `f4_norm_slice_terminal_independent.py` (15 s): PASS, 75,816 target-orbit lines, 261 four-gate parents, 0 four-gate hits (so slice cost >= 5),
  19,491,273 fifth-gate lines, 551 hits (so cost exactly 5), 69 terminal spaces equal to `f4_norm_slice_terminal.npz`.
  The older README line "not re-run, needs r3_five_tree.pkl and the R3 lookup arrays" is out of date: the tree builds from `r3_affine_orbits.npz` (shipped) in seconds and the
  independent census does not use the lookup arrays. (Same code family as the main search: the tree, `prime_atta_r3.py`, `rref`; not a second implementation of the tree.)
- Text only (TAKEN_FROM_PACK_TEXT): (a) the F81* multiplicative symmetry is transitive on the 40 projective forms, so a six-gate circuit may start with x0^2
  (I confirmed transitivity: premise 3, q=1 has one orbit); (b) both nonzero x0-slices have exact cost 5 and are identified by input negation; the first gate is
  constant on a slice, so the other five gates must each add an independent dimension on both slices; (c) deduplication by full RREF span is sound;
  (d) fewer than six gates is impossible by the same slice bound (a 5-gate circuit padded with x0^2 as first gate gives the same contradiction; my reading, not coded).
- Completeness of the flag tree (every reachable 4-gate space up to the group) rests on the code's own orbit/stabilizer assertions; no second tree implementation.
- Used by the final statement as: every gate of a 7-gate circuit is irredundant (a redundant gate would give a 6-gate circuit).

**2. Reduction to bank classes q <= 4 (circuits with 5 or more first-layer forms cannot occur). Packs: `norm-seven-coverage` text + `f4_norm_depth2.py` + `f4_norm_depth3_decider.py`.**
Argued in `PRIME_ATTA_Norm_Seven_Coverage.md` ("Exhaustive partition") and `PRIME_ATTA_Norm_Depth3_README.md`. My reading of the structure:
- q = 7: every gate squares an affine form, output has degree <= 2; N has degree 4. Trivial (TAKEN_FROM_PACK_TEXT, my reading, not coded).
- q = 6: one non-first-layer gate (A+L)^2 with A quadratic. The degree-4 part of N would equal e*A^2. `f4_norm_depth2.py`: 0 single-square matches over all 29,524 projective quadratic forms.
  REPLAYED_HERE (run again by me, JSON equal; needs only the degree-4 part, so the test is a necessary condition and sound).
- q = 5, two non-first-layer gates, parallel: degree-4 part = e A^2 + g B^2. The same script finds exactly 2 matching pairs, all four pencil members (A, B, A+B, A+2B) of full rank 4 (REPLAYED_HERE).
  The last inference (rank 4 needs at least 4 squares in each coefficient vector, so a 2-dimensional pencil needs a [5,2,>=4] ternary code, which does not exist) is NOT in the pack's code. I brute-forced it:
  the best minimum weight over all 2-dimensional subspaces of F3^5 is 3 (`work/premises/grs.py`, REPLAYED_HERE), so q = 5 parallel is impossible. The pack states only "excluded by earlier complete computations".
- q = 5, chained: `f4_norm_depth3_decider.py` COMPLETE, 2,391,484 projective forms in 7,718 orbit representatives, 0 matches, first-layer bank relaxed to all quadratics (REPLAYED_HERE again by me, JSON equal; 28 s).
  The degree argument (gauge the biases, top input has degree <= 4, 31 high-degree equations on 14 unknowns) is TAKEN_FROM_PACK_TEXT; `test_f4_norm_depth3.py` JSON equal in the R81 replay.
- Not checked (NOT_CHECKED): the manifest's remark that every remaining q <= 4 circuit "has at least one edge between two non-first-layer squares (all depth-two cases excluded)". The coded depth-2 test
  handles at most two top squares; for q <= 4 (three or more parallel tops) only a comment in `f4_norm_depth2.py` and a derivative-degree assertion (1600 of 1600 degree 3) exist. I did not find whether the q3/q4 engines of packs 2 to 5 USE that remark;
  the q2 rebuild here does not (its stages need only irredundancy on slices, not depth).
- Redundant duplicates: two gates with the same form are redundant ((f+a)^2 lies in span(1,f,f^2)); gates with constant argument are constant. Premise 1 forbids them.

**3. Aut(N) and the orbit counts 1 / 8 / 69 / 605. REPLAYED_HERE by independent code (`work/premises/orbits.py`, own F81 arithmetic, stdlib only).**
- Truth table: x^40 in F3[t]/(t^4+t-1), index 27x0+9x1+3x2+x3 with x0 = coefficient of 1: 81 of 81 equal `_q4_input.txt`; the manifest's `truth` list equals it too.
- The 320 maps x -> lam x^(3^k) are 320 distinct matrices, each satisfies N(Ax) = +-N(x) (160 with +, 160 with -), and act as 160 permutations of the 40 projective forms.
- Orbits of unordered projective q-subsets (all C(40,q) subsets enumerated): q=1: 1 orbit, weight 40; q=2: 8, 780; q=3: 69, 9880; q=4: 605, 91390; total 683 orbits, weight 102090.
- All 683 manifest records map to 683 distinct orbits of mine with equal weight (0 mismatches), so the manifest's id list is a complete, non-overlapping partition of all banks with q <= 4.
- Soundness needs only that these 320 maps ARE symmetries (shown); "no other symmetries exist" (pack: prefix counts 1,8,8,4) is not needed (a smaller group would only give more orbits).
  Translation of inputs: constants are free in gates and readout, so banks are sets of projective LINEAR forms; the pack's remark that translations give no extra symmetry is irrelevant for soundness.
- Sign: N(Ax) = -N(x) maps a circuit for N to one for -N by negating the readout (TAKEN_FROM_PACK_TEXT, trivial).

**4. q4: 605 classes. Packs 1, 2, 3 (191 + 272 + 142). REPLAYED_HERE in the R81 replay (README section 4 table: seven-rank3 decider log equal, `pair.exe` 247/272, `triple.exe`, `full81_bias.exe` 272/272 with 30/30 controls, torus family, `q4_shift_decider.exe` 142/142; manifest 196 excluded).**
I did not re-run these; I recomputed that the lists sum and are disjoint (item 0). The written logic is TAKEN_FROM_PACK_TEXT (read for consistency with counts by the R81 workers, not re-proved):
the dimension test "d + 7 - q < 5 impossible; d + 7 - q = 5 forces containment in one of the 69 optimal spaces on both opposite slices; a 6-dimensional slice span is NOT covered by the 69" (the Depth3 README says so itself),
the tight/torus translation arguments, and (packs 2/3) that "tight" restrictions on H16 / translated tori give necessary conditions only. Pack 3 states it reuses the pack-2 decider.
Premise 1 enters here (69 spaces, irredundancy).

**5. q3: 69 classes = 5 collinear (pack 1) + 6 (pack 4) + 58 (pack 5). REPLAYED_HERE in the R81 replay (q3 tight decider log equal; pilot: `q3_reuse.py`, `q3_terminal.exe`, `q3_face_full.exe`, GROUP EXCLUDED 6 of 6; complete: 19 groups, 58 excluded, 0 hits, 19/19 and 19/19 legacy matches, 38 batch files and 18 q2 logs identical).**
Also CH README section 2: `SHA256SUMS` of the Q3 pack 362 of 362 ok. 64 of 64 rank-3 classes replayed (CH README). Each of the 58 uses an actual inverse affine map on the whole truth table with asserts (pack text);
the batch generator covers the 58 by 19 representatives greedily (TAKEN_FROM_PACK_TEXT; the covering was checked by the packs' own asserts in the replay). The shared C++ is listed in item 3 below.

**6. q1-0: closed from Gemini's route, replayed from the chat's code (TAKEN_FROM_CHAT_ONLY for the argument, REPLAYED_HERE for the code).** `CH/q1-0-route-replay` (STEPS.md, replay-result.json, argument-map.json): 14 code cells + audit cell rebuilt from the chat text, printed output identical;
4,080 of 4,080 orbit-reduced (26,520 of 26,520 full) second-layer branches excluded; the coded pipeline never loads a q2 result (argument-map "depends_on_q2"). So the final ledger needs q2 closed only as a separate class,
not as an input to q1-0. For exact q1 (one first-layer form) a second gate with a linear argument would create a second first-layer form, so "promoted to q2/q3/q4" in the chat is a partition remark, not a dependency (my reading).
Open items from the second reader (CH README section 5, argument-map `possible_gaps`): orb06_fix slice choice (t1 slices 0 and 2 although one is marked not tight); the single non-tight survivor rests on log asserts;
h54 controls 15/15 (an earlier 12-control version missed one; the miss was a control-chart error, `CH/CONTROL-MISS-AUDIT.md`) are not in Gemini's control bundles; no control for the 415 H36-face exclusions beyond those; the 147/18/27 dependent split not fully derived;
sign/shift symmetry folded into orbit representatives without a written proof; three C++ programs read by search, not line by line. The "682/683" and "683/683" lines in the chat are printed text, not computed. The Q1 zip itself is not on this PC (rebuilt package: same 419 entries, different size, per-file hashes not comparable).

**7. Circuit model (g). Mostly TAKEN_FROM_PACK_TEXT, partly REPLAYED_HERE.** Gate = (affine combination of inputs and earlier gates)^2 over F3 (a function: 0 if the argument is 0, else 1); readout affine; acyclic, any fan-out;
constants and signs inside a gate argument change nothing because (u + c)^2 - u^2 = 2cu + c^2 lies in the earlier span (arch: PLAN section 0; numerically 1080 of 1080 random circuits x slices in M2).
Reading, not coded: the final output must equal N on all 81 points as a function, not as a polynomial before x^3 = x reduction. The 8-gate tower: REPLAYED_HERE by me (`verify_tower8_independent.py`, own arithmetic, 81 of 81; the wrong-coefficient-order control gives 33).
Irredundancy comes from premise 1 only (R >= 7); if premise 1 fails, the whole partition changes.

**8. Partition: every 7-gate circuit has exactly one bank class.** For a 7-gate circuit (all gates irredundant by 1), call a gate first-layer if its argument is an affine function of the inputs. Because the gates are independent modulo affine functions,
a gate whose argument involves an earlier gate with nonzero coefficient is not affine as a function (arch GAPS 6; numerically only for g3). The set of first-layer forms up to sign is the bank; q = |bank| (distinct by redundancy); q = 0 impossible (a first gate reads only inputs);
q >= 5 by premise 2; the bank lies in exactly one of the 683 orbits (premise 3, REPLAYED_HERE: the 683 manifest ids biject with the orbits). TAKEN_FROM_PACK_TEXT + my reading; the only coded parts are those named. A class engine may prove more than the exact-bank case (it may treat all circuits CONTAINING the bank); that does no harm.
The q2 plain/dependent split (PLAN section 2) is the consistency check inside this: a circuit with first-layer set exactly {f0,f1} has g3 non-plain.

**9. The q2 rebuild (this project). FINAL STATUS (lead, 2026-12-22 23:40): REPLAYED_HERE, all 8 banks CLOSED in the ledger, with the limits below.**
A certificate for each of the 303 branches per bank (288 independent non-plain + 15 dependent non-plain), 2,424 in all, is listed in `shared/final_ledger.json` (55,300 certificates) and re-derived by a separately written auditor (`work/ledger/audit_ledger.py`: 0 missing, 0 extra, deleting/flipping evidence is caught).
* 2,294 independent branches: an excluded 36-point record (pack face stage; the exact independent 36-point engine `work/h36x` agrees on 60 of 60 sampled cases).
* 10 independent branches (q2-0-10 two, q2-0-30 eight): only the 81-point stage. Checked by a second, independently written implementation (`work/second81`, exact enumeration of all 36-point chains and all 6,561 lifts each: 46 of 46 verdicts excluded, 0 witnesses, planted circuits found 121 of 124 with the other 3 not tight, all 8 mutants killed, agrees with `lift81q2` on 70 of 70 rows), by 120 planted circuits of exactly these types (`work/survctl`: 618 of 618 claim records alive, 0 false exclusions) and by a mutation review (`work/review81`: 25 mutants, 18 killed, 6 harmless, 1 test gap).
* 120 dependent branches: closed by tightness (two implementations agree on all 72 cells; `work/depaudit`); the thinnest one, q2-0-10|010010, rests on the single flag q2-0-10@00.
* Skeptic panel (stage 3, `work/mathskeptic/ATTACK.md`, `work/pairing`, `work/reviewface`, `work/replay`): no hole demonstrated in lemmas L1 to L9; every input folder's ids file re-derived and equal (1,437 of 1,437), every record equal to an independent rebuild from N (6,708 of 6,708 real, 1,174 of 1,174 control); mutation review of the 36-point stage (54 mutants, 26 killed, 27 survived as equivalent or test gaps, 1 not completed); clean-room replay of everything from the raw inputs: 44 PASS, 0 DIFF (`REPLAY.md`, `replay/REPLAY_RESULT.md`).
* Still true (limits): the shared C++ core (RREF, expand, binary sieve, face/lift) has no second implementation written from scratch for the 36-point face stage (`work/second81` and `work/h36x` reuse parts of the dep_h36 lineage); `lift81q2` and the face program never check that their ids file belongs to the target (re-derived and equal everywhere here) and have `assert()` calls with side effects (a `-DNDEBUG` build is wrong; none was used); premises 1 and 2 (R>=7, at most four first-layer forms) are taken from the packs as in the earlier items; the 48 redundant dependent tuples (6 per bank) are closed only by R>=7.
Rules kept: a bank counts as closed only from certificates, never from printed counts; programs that stop on an assert are NO CLAIM.

**10. Other premises found.**
- (10a) Premise 4's q3/q4 results are tied to ONE truth table and one chart convention; manifest truth, `_q4_input.txt` and my own x^40 agree (81/81).
- (10b) The final statement also needs R <= 8: REPLAYED_HERE (see 7).
- (10c) Compiler/platform: C++ built with g++ 16.1 `-static -include cassert`; dynamic builds crashed here; an assert exit (3221226505) means NO CLAIM.
- (10d) The pack READMEs contain claims of independence ("Gemini independently found 68/72") that no file here confirms; the packs share decider and graph code (item 3).
- (10e) Programs that print "excluded" must be checked for coverage by a ledger auditor (PLAN section 7); the chat's 683/683 audit is prose.
- (10f) The SMT files in pack 1 (z3 proof for 7 independent quadratic gates) are not used by the ledger and were not run.
- (10g) Novelty versus literature: not checked. No Lean/kernel proof of any step.

## Item 3. Shared C++ (Q3 pack `norm-q3-complete-closure`) versus the q2 rebuild

| Pack program (lines, sha256 first 12) | Used by q3 closure | Used by the q2 rebuild | How |
|---|---|---|---|
| `q3_terminal_binary.cpp` (162, 1ae909d05ab5) | pack 5: terminal V2/V3 graph of each of the 19 groups; the q1-0 route reuses its graph family too (q3_terminal_multi) | `work/indep/cls.cpp`: batch classifier with the same `expand()`, `make_key()`, RREF and binary-coset sieve (61 differing lines, main only); `work/lift81/pack_q3_terminal_binary.cpp` builds the terminal ids for `lift81q2`; `work/indep/q2_reuse_face.cpp` via ids | shared core = Vec/RREF/expand/binary sieve |
| `q3_face_batch.cpp` (198, 9ad6147fb443) | pack 5: H24 to H36 face test (masks 1,2,4) and the full 81-point lift (mask 8) | (via q2_reuse_face, see next row); its mask-8 stage is NOT used for q2 (it is sound only for the plain variant c' = (0,0)) | |
| `q2_reuse_face.cpp` (198, 36331e7ded81) | the pack's q2 cascade seed (124 of 288 matched, 45 excluded) | `work/indep/q2_reuse_face.cpp` is identical to it (0 differing lines after removing whitespace; only 3 lines differ from `q3_face_batch.cpp`: the face argument, the mask loop and one message); `lift81q2` reuses its H36 first pass | stage B of the rebuild |

So a bug in the shared Vec/RREF/graph/lift code (expand, make_key, insert_rref, klift, the binary sieve, the face mask handling) would hit both the q3 closure (58 classes of pack 5, and the 6 of pack 4 through the older `q3_terminal.cpp`/`q3_face*.cpp`) and the q2 stages A and B. Stage C (81 points) of the rebuild is a new program (`lift81q2.cpp`, 445 lines); the dependent branches use `tight_a/tight_b/dep_h36` (new code, not derived from these three).

Independent evidence that exists (none of it independent of the shared RREF/graph code, except where noted):
1. Legacy comparisons in the pack: `q3_terminal_legacy` (all-projective-input non-binary predicate) 19/19 equal; `q3_face_legacy` (older top-input enumeration) 19/19 equal. The pack itself says "both runs share the underlying RREF graph and lifting implementation". Replayed in R81.
2. Pilot equality: binary sieve vs the older method on the pilot: 685,701 W3, 1,853 compatible, 523 viable predecessors (pack text; `test_bwd_h24` here: backward oracle = forward scan on 2,000 W3, 0 mismatches, 1,747 full-scan hits, CH README section 2).
3. Planted controls: the pilot pack ships `q3_lift_controls.cpp`, `q3_full_controls.cpp` (replayed, logs identical). The complete pack adds none ("reuses those tested lifting routines"). In the q1-0 route 3/3 per lifter and 15/15 for h54 (CH).
4. Two implementations of the tightness predicate in the rebuild: `tight_a` (bit-sliced, binary sieve) and `tight_b` (no binary trick, no bit-slicing, different RREF) agree on 72 of 72 cells and 17 of 17 controls (depaudit). This tests the cost-5 predicate on H36, not the H24 graph code of `cls.cpp`.
5. `lift81q2` against the pack's own mask-8 stage: 144 of 144 agree on variant (0,0); 36 of 36 planted controls HIT; 144 of 144 mutants excluded; and the pack mask-8 path falsely excludes 32 of 32 planted nonzero-variant circuits (so it is unsound for non-plain q2, sound for the q3 plain case). Source: `work/lift81/README.md`, results/. (Shares the pack's H36 pass.)
6. No mutation test of the pack's C++ sources themselves (change a line, see a test fail) was found anywhere: NOT_CHECKED. The Q3 pack's own controls were built in the pack's chart; the control-miss lesson (CH/CONTROL-MISS-AUDIT.md) applies.
7. The q1-0 route's replayed outputs equal Gemini's printed outputs, which shows the code runs the same; it is not an independent check of its correctness.

Net: for the shared core the strongest checks are the legacy-predicate agreement (a real second predicate, same graph code) and the planted controls; a bug in the common RREF/graph layer is not ruled out by anything independent. A second implementation of the terminal graph (not derived from `q3_terminal_binary.cpp`) would remove that single point of failure; it does not exist yet.

## Item 4. Limits paragraph for the final README (12 lines)

The statement "R(N81/3) = 8" is computer-assisted: it is a computer search, written arguments and code written by GPT, Gemini and Claude agents, and it is not a Lean or other machine-checked proof.
The lower bound 7 rests on a complete search over six-gate circuits that uses the 69 optimal five-gate slice spaces; I re-derived those spaces here from the flag-tree code, but with the same code family as the search.
The reduction to banks with at most four first-layer forms (no circuit with five or more) and the case partition into 683 symmetry classes are written arguments; the class counts 1, 8, 69, 605 were recomputed independently here.
Of the 683 classes, 674 (all q3 and q4) come from packs written by GPT and Gemini and replayed here by their own scripts; the q1-0 class comes from code in a chat transcript; the eight q2 banks are rebuilt here.
The packs share decider and graph code (RREF, graph expansion, face and lift routines), so an error there would affect many classes; the legacy comparison and the planted controls do not remove that single point of failure.
Controls must be built in the engine's own chart; a program that stops on an assertion gives no claim, and a printed total such as "683 of 683" is text until a ledger audit recomputes it from certificates.
Several argument steps were read, not re-proved, and a few remarks (the "at least one chained edge" restriction for q at most four) were not traced to their use.
Novelty against the literature and independent human review have not been done, and the models counted here are squarings only (no hardware or quantum cost claim).
