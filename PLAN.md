# q2 closure of the F81 norm: plan and exhaustiveness argument (worker "arch", 2026-12-22)

Status: computer-assisted, no Lean. Everything numeric below was computed on this PC by
`work/arch/arch_verify.py`, `dep_slices.py`, `stab_orbits.py`, `make_case_split.py` (results in the `*_result.json`
files next to them, machine-readable split in `shared/case_split.json`). Nothing here closes a bank by itself; this
file says what must be run and what counts as closed.

## 0. Definitions

- N(x)=x^40 on F81=F3[t]/(t^4+t-1), 81 points, index 27x0+9x1+3x2+x3 (verified: x^40 in the basis 1,t,t^2,t^3 with
  x0 = coefficient of 1 reproduces the 81 truth values). Aut(N) = {x -> lam*x^(3^k)}: exactly 320 maps (verified),
  N(Ax)=+-N(x).
- Circuit: g_j=u_j^2, u_j in V_{j-1} (affine combination of inputs and earlier gates), V_j=V_{j-1}+<g_j>,
  N in V_7 (span of 1, inputs, gates). Constants and signs in u_j do not change V_j (u+c)^2-u^2 = 2cu+c^2 in V_{j-1}.
- Bank {f0,f1}: pair of distinct projective linear forms. 780 = C(40,2) pairs, 8 Aut-orbits with sizes
  160,80,160,80,160,80,40,20 = the weights of q2-0-1,3,4,5,6,10,28,30 (verified by orbit computation; stabilizer
  orders 2,4,2,4,2,4,8,16).
- Exact q2 case = circuit whose first-layer (affine-argument) gates have forms exactly {f0,f1}. Chart y=M x with
  y0=f0, y1=f1, y2,y3 unit-vector completions (as in q2_reuse_prepare.py). Gauge g1=y0^2, g2=y1^2 (offsets are
  absorbed: (y+a)^2 = y^2 + affine). V1 = affine + <y0^2,y1^2>, dim 7.
- g3 = first non-first-layer gate: u3 = L.y + c1*y0^2 + c2*y1^2 (mod constants, sign), L in F3^4.
  independent: (L2,L3)!=(0,0); dependent: L in span(y0,y1); plain: c=(0,0).
- Slice s=(s0,s1): D = H36(s) = {y0!=s0, y1!=s1} (36 points), S24(s,L3,t2) = D and {z2!=t2} (24 points),
  z2 := L3.y. K1=[y0=s0], K2=[y1=s1] (indicators, 81-point functions).

## 1. Verdicts on M1..M7 (lead's statements)

| M | verdict | evidence / correction |
|---|---|---|
| M1 | CONFIRMED | proof above; redundant gate => 6-gate circuit, contradicts R>=7 (external premise); first-layer gates reorderable to the front (V_j only grows); two first-layer gates with the same form are redundant since (f+a)^2 in span(1,f,f^2). Exact F={f0,f1} forces g3..g7 non-first-layer: g3 has c!=(0,0) (independent) or is a non-plain dependent gate. |
| M2 | CONFIRMED | 40 random full 7-gate circuits x 9 slices x 3 t2 = 1080/1080 per bank (all 8 banks): g1,g2,g3 restrict into affine|S24 (dim 5), u_j|S24 lies in the chain span, output in V7|S24. |
| M3 | PARTLY | logic CONFIRMED (cost5(N\|D)>=5 => g3..g7 irredundant on D). Counts 68/72 NOT recomputed here (tight worker). CORRECTION: D-tightness is NOT needed for the independent S24 argument (only cost>=4 on S24 is, see M5); its real use is the dependent branch (sec. 4.2) and as a prefilter. Pack logs (q2_tight_test): origin viable V3 = 0 for 6 banks, 18 (q2-0-5) and 6 (q2-0-30) at origin; shifts @01,@10,@11,@12 all 0 for those two. |
| M4(a) | CONFIRMED + EXACT FORMULA | exact linear part on slice s: L3 = L + c1*(tg0-s0)*y0 + c2*(tg1-s1)*y1 (360/360); gauge tg=0: L3 = L - c1*s0*y0 - c2*s1*y1. So L3 = L at the origin slice but NOT elsewhere. 36 projective directions L3 per bank/slice; each case (bank,s,L3) has 9 preimages (L,c): 8 non-plain + 1 plain. All 3 t2 are simultaneous necessary conditions; one excluded t2 excludes the case. |
| M4(b) | CORRECTED | on D, g3 of a dependent gate is either affine on D or exactly base6=span(1,y0,y1,y2,y3,y0y1)|D: 3645 / 2916 / 0 other over 6561 (tg,a,b,c,s) combos. But which one depends on the slice: y0y1-coefficient on D = (a-s0*c1)*(b-s1*c2) (0 mismatches over every (tuple, slice) pair of the 16 spaces). Every non-plain dependent space is affine-on-D on 3 or 5 of the 9 slices, so on a tight such slice it is closed by M3 alone, with NO base6 reach test (sec. 4.2). The lead's "reachable from base6 on EVERY tight slice" is the wrong quantifier. |
| M5 | CONFIRMED | q3_terminal_binary asserts target not in V3 (cost<=3 aborts); 0 hits and no abort = cost>=5 (all 4 gates, complete enumeration of V1,V2,V3 and the binary sieve). cost>=5 closes at once, cost 4 gives the viable-chain graph, cost<=3 = slack (no verdict at that (s,L3,t2)). |
| M6 | CONFIRMED, with correction | dims: V2^(c)|81=8, |D=6, |S24=5; kernels D->S24 dim 1, 81->D dim 2 (= span(K1,K2), verified), 81->S24 dim 3. u3 = z2 - c1*K1 - c2*K2 + const (360/360), so c'=-c. Nine V2 spaces per L3, 324 distinct per bank, dim 8 each. mask-8 base (affine+[z0=0]+[z1=0]+[z2=0]) equals ONLY c'=(0,0). CORRECTION: (0,0) is a plain third gate = q3 circuit already excluded; the real q2 81-point stage has EIGHT variants, and the mask-8 run (pack's q3 stage, the 197 s q2-0-1-0111@0 run) excludes nothing new for q2. The H36 face test (mask 1/2/4) is sound and variant independent. |
| M7 | CONFIRMED | the q1-0 control v1 miss: control chart used L, but the engine chart needs the exact L3 of the slice, which differs from L when c!=0 and s!=tg (formula above). Build every control by computing L3 with a linear solve on the control's own truth table (as arch_verify.py does) and run the real pipeline code. |

## 2. Complete case split (exact, per bank; identical for all 8 banks, verified separately)

| family | count per bank | 8 banks | status |
|---|---|---|---|
| independent, c=(0,0) (plain third form) | 36 | 288 | q3 circuits, covered by q3 ledger |
| dependent plain (c=0, L=a*y0+b*y1, both !=0; one V2 space y0y1) | 1 | 8 | q3 (collinear triple, "rank-deficient" q3 classes) |
| independent non-plain (36 L x 8 c) | 288 | 2,304 | MUST CLOSE (= GPT's 2,304) |
| dependent non-plain (rank-1 2x2 matrices (a,c1)x(b,c2), 15 of 16) | 15 | 120 | MUST CLOSE |
| total V2 spaces | 340 | 2,720 | independent 324 + dependent 16 (q1-route analogue: 340 = 324 + 16) |

Checks: the 324 independent V2 are pairwise distinct (each space has exactly 2 tuples: +-u); no overlap between
c=0 and c!=0 families, none between independent and dependent. Redundant third gates (u3^2 in V1, e.g. u=y0^2)
do not occur (they would give a 6-gate circuit). On D (origin slice) the first-square extension spaces are 36
independent + 1 dependent (base6) = 37 (confirms the pack README).
Branches to close: 288+15 = 303 per bank, 2,424 in total.
Higher gates g4..g7 are not constrained (any V-chain); requiring them non-first-layer is allowed but not needed.
Completeness of the whole ledger needs the q3 closure of all C(40,3)=9880 triples (open weights 9360 + 520
closed earlier, 520 not checked here) and the q4/q1-0 ledgers; plain q2 circuits are exactly such q3 circuits.

## 3. Stages (what closes what)

Cases are indexed by (bank, slice s, direction L3) and t2 in F3. Branch (L,c) maps at slice s to case
L3(s)=L-c1*s0*y0-c2*s1*y1 (renormalized: first nonzero 1, sign flips t2 and c). At fixed s every case has exactly
8 non-plain branches. A branch is closed if ANY slice closes its case (union over slices).

- Stage A (S24 terminal, variant independent). Target N|S24 transported to the H24 reference (7776 symmetries =
  48 signed permutations x 162 (scale, shears, shift) of the 4th coordinate; completeness argued, not run) and matched to a terminal graph. Needs cost over base5'=span(1,y0,y1,z2,z3) >= 4.
  cost>=5 (no viable V3): case closed. cost 4: graph of viable (V1,V2,V3) chains + all binary roots; go to B.
  cost<=3: slack, no verdict. 3 values of t2 give 3 independent tries.
- Stage B (S24 -> H36 face, variant independent; kernel dim 1, mask = reference coordinate of z2; pack code
  q2_reuse_face.cpp, q3_face_batch with mask 1,2,4). Empty surviving W3 set = case closed for all c.
  H36_HIT = not closed.
- Stage C (H36 -> 81, variant dependent, 8 runs per unresolved case, c' in F3^2 \ {0,0}). New code needed:
  base basis on 81 points = 5 affine rows (pivots on the 24 S24 coordinates) + 3 kernel rows built from
  K1, K2 and (z2 + c1'K1 + c2'K2)^2 (not the mask-8 face squares); then lift each chain gate by gate with
  3^3=27 kernel choices per gate (klift with d=5,6,7,8), final gate by the binary root list. Optional cheap
  prefilter on H54 (K2 off): only c1' enters (and symmetric for K2), as in the q1 route (183 of 415 closed
  there). A surviving HIT_81 is a candidate witness: recover and evaluate it; do not call it a closure.
  Code to adapt: q1route/replay/src/0226542_lift81_cpp.cpp (general V2 base, 3 planted controls),
  work/lift81 (other worker), pack q2_reuse_face.cpp.
- Stage D (dependent branches; sec. 4.2).

Slack handling for a case (bank,s,L3), in order: (1) other t2; (2) other slices (the 8 branches scatter over
different cases at other slices because L3 shifts by c1*(s0-s0')*y0 + c2*(s1-s1')*y1); (3) H36 terminal with base6
(affine + z2^2, 4 gates, variant independent; graph size and run time unknown, not tried); (4) stage C directly from a tight S24
chain of another t2; (5) 81-point full terminal (infeasible, listed only for completeness). If all fail the
branch stays OPEN and the bank is not closed.

## 4. Slices and the dependent branch

4.1 Slice choice. Independent branches: any slice works; prefer (a) slices where cost over base5' on S24 is 4
exactly and an existing q3 graph matches (124 of 288 pack cases at one slice), (b) origin slice (L3=L, all c
share one case: 36 cases per bank, up to Aut stabilizer 72,36,72,42,72,42,22,10 = 368 (bank,L3,t2) targets),
(c) the pack's shifted slice @01 for q2-0-5 and q2-0-30 (origin is cost 4 there). Total S24 targets over all
slices: 8 x 9 x 36 x 3 = 7,776.

4.2 Dependent non-plain (15 per bank). Rule: if slice s has cost5(N|D(s))>=5 and the branch is affine on D(s),
it is closed (g3 redundant on D, 4 gates left, impossible). Affine slices per branch: 3 (6 spaces) or 5 (9
spaces); with >=7 tight slices out of 9 every branch has a tight affine slice (tolerates any 2 non-tight slices,
not 3; dep_slices_result.json lists the slice sets). The tight worker has verified per-slice tightness for all 72
(bank,slice) targets with two implementations (shared/tight_slices.json: tight slices 9,9,9,8,9,7,9,8; non-tight:
q2-0-5 @00, q2-0-10 @01 and @02, q2-0-30 @00). Combined with the affine-slice sets (work/arch/dep_cover.py, result
dep_cover_result.json): ALL 15 non-plain dependent branches of ALL 8 banks have a tight affine slice, so all 120
dependent branches are closed by D-tightness alone, no new search, no base6 reach test, no 81-point dependent
lift. This rests on the formula above and on the tight worker's data (a control for the formula: 0 mismatches). Fallback for any branch left: base6 reach on a tight slice where the
branch is base6 (Gemini's q2_dep_test D3 stage + last two gates), then 15 dependent bases on 81 points
(adapt 0325900_dep_lift81_cpp.cpp).

## 5. Verdict logic per bank

closed(bank) iff all 303 branches have a certificate: (type D0) dependent branch on a tight affine slice;
(type A) some (s,t2) with cost>=5; (type AB) stage B empty; (type C) stage C empty for c'=-c at its case.
The independent cases are decided per case, the 8 branches of a case share A/B, differ only in C.
Verdict per bank is OPEN while any branch has no certificate or any HIT_81/slack remains; HIT_81 triggers
witness recovery (possible counter-example to R(N)=8). Global ledger: 675 + (number of closed q2 banks);
683/683 needs all 8.

## 6. Planted controls (each built by the engine's own prepare code, truth table replaced)

For every control: random valid 7-gate circuit of the case's shape (g1,g2 first-layer with random offsets tg,
g3 with prescribed (L,c) or dependent (a,b,c1,c2), g4..g7 random with at least one non-affine argument,
random readout with g7 coefficient != 0). Compute L3 for the slice by solving u3|D = L3.y + const (not by
reading L). Required controls:
1. chart control: formula L3 = L + c1(tg0-s0)y0 + c2(tg1-s1)y1 equals the solved L3 (done: 360/360).
2. stage A: for every distinct terminal graph used (and for the new graphs), planted chains give HIT (graph
   contains the planted V2/V3 and the final root); a planted target of cost<=3 must be reported as slack, not
   closed; 40+ per graph group.
3. stage B: planted circuit's D-restriction must be H36_HIT for the face mask of its chart.
4. stage C: for each of the 8 variants c' and a spread of L3 classes (all 8 banks): planted circuit with that
   c' must HIT_81; the same circuit run with a wrong variant must be EXCLUDED at least once per (bank) (teeth).
   A control with c'=(0,0) must HIT only under the mask-8 base.
5. dependent: planted dependent circuit on a slice where its g3 is affine: the tightness checker run on the
   planted D target must NOT report cost>=5 (it is reachable with 4 gates); on a base6 slice likewise.
6. tightness checker: planted reachable targets (cost 4, cost<=3) classified correctly.
7. coverage auditor: removing any one branch certificate from the ledger must make the audit fail.

## 7. Acceptance criteria for "bank closed"

(i) ledger lists all 303 branches by (L,c) / (a,b,c1,c2) in the gauge tg=0, recomputed independently of the
pipeline (an auditor re-derives branch -> case at each used slice with the exact L3 formula and checks each is
covered; counts reconcile: 288 x 8 = 2,304, 15 x 8 = 120, plain 296); (ii) every certificate re-run from
scratch by a second program (or the legacy/non-binary predicate for stages A and B, as the pack did);
(iii) the controls above pass for every stage and case type used by that bank, built in the engine chart;
(iv) no ASSERT/abort, no slack case silently treated as excluded; (v) wall time/log and sha256 of the
truth table, input files and binaries recorded; (vi) the statement is "computer-assisted, no Lean".

## 8. GPT's counts

2,304 = 8 banks x 36 L3 directions x 8 nonzero (c1,c2) = 8 x 288 (the number of independent non-plain V2
spaces, reproduced exactly); 288 in the pack README = 8 x 36 (cases, before the 8 variants). Confidence about
90 percent. "Dependent and promoted branches" = 120 dependent non-plain + 296 plain (not stated how GPT closed the
120; sec. 4.2 gives a route). The numbers 3,468 / 1,592 / 1,876 (q1 route notes) were not found in the library
chat file and are not reconstructed. The pack's 124 matched / 45 excluded cases and the 144 tests / 50 excluded
tests in q2_reuse/*/face.log are sub-counts of the 288 cases x 3 t2, stages A+B only.
