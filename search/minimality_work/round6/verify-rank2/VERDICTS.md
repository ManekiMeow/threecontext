# Verification of direction rank2 (round 6), adversarial referee

Start: Thu Dec 24 19:21:16 UTC 2026.  Deadline (50 min): 20:11 UTC.

Verdicts are appended as soon as they are reached.

PAUSE: external pause from about 19:25 UTC (24 Dec) to 04:28 UTC (25 Dec). Working time used before it: 4 min.
REVISED DEADLINE: 05:14 UTC, 25 Dec 2026. (Files of round6/rank2 unchanged since 19:18 UTC, 24 Dec.)

## Log
* 04:30 read CONTEXT2-6, exclusions/13 (3.53-3.62, 3.66, 3.68, 3.73-3.78, 3.82-3.85), rank2/NOTES.md and all scripts.

### 04:35 Reruns and independent branch and bound (first batch)
* bb_tail.py easy/hard rerun: 42 + 248 + 487750 boxes, largest certified value 1.165667, 10 s (identical to the claim). bb_two.py rerun:
  identical box counts, including 63 + 11518 for (7/12, 0.745).
* ref_bb.cpp (own C++ code; parameters b_j = arccos(k_j)/2 instead of k_j, convex search in mu, a posteriori bound of tr(M)_+ by
  residuals, 1e-8 added for rounding): RK2-TAIL3 closes for all four sign types (+,+), (r,+), (+,r), (r,r) at the target 1.1656:
  boxes 116 / 536 / 536 / 414692, largest residual 2.4e-12, 4 s.
* ref_bb.cpp on RK2-TAIL2: closed for (3/4, 0.58), (2/3, 0.70), (7/12, 0.745), both sign types (+1 and reflection); at most 12494 boxes.
* ref_bb.cpp on RK2-TAILSUM at 1.83: closed for (+,+), (+,-), (-,+), (-,-), (r,+), (+,r), (r,-), (-,r). (r,r) at 1.86: running.

### 04:38 Verdicts on the hand proofs (every step re-derived by hand; numerical checks follow below)
* **RK2-ID: correct.** (a)-(f) and the row, column, reality and Gram identities (e)-(j) of NOTES entry 2 re-derived.
* **RK2-HALF: correct.** S = Pi_Y+Pi_Z-1, D = Pi_Y-Pi_Z, S^2+D^2 = 1, SD = -DS, Sw = -w/2 give all formulas in any realization.
* **RK2-RED: correct.** SEV-HALF8 is now Proposition 3.84(a); its hypotheses (|A|,|B| >= 10, S_A cap S_B = C psi, multiplicity >= |A|-2)
  hold in case (2).
* **RK2-DUAL: correct.** The last sentence (general V) is |tr(VY)| <= ||V|| tr|Y|; the duality is max-flow min-cut plus the step
  N(I) subset N(S') - S'.
* **RK2-D5: correct.**
* **RK2-POLAR: correct.** (The '4-cycle' statement is about four distinct classes; it follows from the same computation for classes.)
* **RK2-56: correct.** (d): 19/12 - 2 sqrt(13/24) = 0.11137, sigma_BC < 0.13863, ||kappa||^2 < 0.03466, sum < 0.18484.
