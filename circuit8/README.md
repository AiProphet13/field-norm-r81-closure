# circuit8: an 8-gate circuit for the F81 norm (upper bound R(N81/3) <= 8 only)

**What this shows.** The file `norm8_circuit.json` is a circuit with 8 square gates over F3 whose output equals N(X) = X^40 at all 81 points of F81 = F3[t]/(t^4+t-1). So R(N81/3) <= 8. `check_circuit8.py` checks this with its own F81 arithmetic (Python standard library only) against two targets: its own X^40 table and the list "truth" in `../replay/inputs/model_input.json`. It also checks the structure: exactly 8 gates, each gate reads only the 4 inputs and earlier gates, the output reads gate values only, all coefficients in {0,1,2}.

**Run** (from this folder, about 1 second each):
```
python check_circuit8.py              # last line: RESULT: PASS
python check_circuit8.py --selftest   # changes every coefficient by +1 mod 3 and reports which changes the check detects
```
Format: gate j = square of (inp . x + prev . earlier gates + const) over F3; the output is an affine combination of the gate values only (`out.inp` must be all zeros, as the definition in `../README.md` says: the output is affine in the gates) and is not squared. Point index 27*a0 + 9*a1 + 3*a2 + a3 for X = a0 + a1 t + a2 t^2 + a3 t^3. The header of `check_circuit8.py` has the details.

**What was run for this folder.** `check_circuit8.py`: RESULT: PASS. `--selftest`: mutants detected 80 of 81. The one undetected change is `gate 0 inp[0]` (1 becomes 2): gate 0 squares the single input x0, and (2*x0)^2 = x0^2, so that change does not alter the circuit. The selftest also rejects a 7-gate circuit, a coefficient 3, a gate with a coefficient on a later gate, an output that reads an input directly, an extra top-level key, and a changed entry of the truth table.

**Where the circuit came from.** It was built by a lab tool from the tower F81 / F9 / F3 and converted into this format; the checker does not trust the tool, it recomputes everything from the field arithmetic.

**What this does NOT show.** Nothing about a lower bound: not that 7 gates are impossible, not that 6 are. It does not show that 8 is the minimum, and it is not a machine-checked (Lean) proof. For what is and is not reproducible from the whole repository see the table at the top of `../README.md`.
