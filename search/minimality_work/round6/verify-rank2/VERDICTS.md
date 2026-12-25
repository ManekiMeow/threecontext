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

### 04:44 Numerical checks of the hand proofs; RK2-DEG+
* **RK2-DEG+: correct.** Every step re-derived. ref_degplus.py: (1) exhaustive enumeration: for j <= 2 no block system exists; for j = 3
  (i = 5, 6, 7) the systems are exactly the 30 labelled Fano planes on T, no block meets S and no T-event has a free slot, so the
  support is disconnected; (2) for (4,6) the traces on T are 30 systems with (n_3,n_2) = (4,3) (Pasch configuration plus three disjoint
  pairs) and 30 with (6,0), all T-degrees 3, as in step (4); (3) certificates alpha and beta in exact fractions: 1 - K K^T >= 0, bounds
  sqrt(3/8) and 89/150, both > 7/12; (4) 1678 random supports: (3/4) max sum w >= 0.6667; with the RK2-D5 hypothesis >= 0.7500.
* ref_ident.py: (A) all test realizations (base, extra incl. degenerate, split): RK2-HALF planes 3.4e-15, multiplicity of 1/2 >= dim K_X for
  all contexts (42 with K_X != 0, dim 8, equality occurs); edge/row/column identities of entry 2 in their general-rank form 3.4e-15;
  D-edge identity 6.8e-16; DUAL on 112 ordered pairs (78 with D_X-edges), LP and random V: no violation, equality for (12,9) in H33;
  LP value = 1 - def to 2.9e-15. (B) 45 own complex models with n_t = 7, 6, 5: all identities of RK2-ID, RK2-RED(1), RK2-56(a)-(c) and
  'tr|Y| = tail number' to 7.8e-15; eig(T+T*) in [-0.242, -0.008]; min of sigma_BC - (3/4) sum ||Pi_A phat_u||^2 = 0.016.
* ref_bb.cpp: RK2-TAILSUM (r,r) at 1.86 closed (5171300 boxes, 69 s). EXTRA: RK2-TAIL3 also closes with the threshold 0.55 instead of 7/12
  (targets 1.099 < 1.1; (r,r) 3335002 boxes, 40 s; (r,+) 728; (+,+) 130), which the attack agent had left undecided.
  Control: (r,r) at 0.99 (below the pointwise maximum 0.9975) does not close.

### 04:47 Interval-arithmetic proof of RK2-TAIL3 (removes the 'double precision' caveat)
* ref_bb_iv.cpp: same bound, but a box is accepted only if interval arithmetic proves Z > 0 and Z - M > 0 (interval LDL*) and
  tr Z - mu/4 - offset + errors <= target; boxes are dropped only by interval tests. RK2-TAIL3 at the target 1.1656 < 7/6: PROVED for
  (+,+) 116 boxes, (r,+) 536, (+,r) 536, (r,r) 414162 boxes (191219 certified, 19062 dropped), 9 s in total.
* **RK2-TAIL3: correct** (argument re-derived by hand: (*) for the true sign operators; W = -1 gives D <= 1/2; phase of block 8 and complex
  conjugation; half trace norm sqrt2 sqrt(db8^2+db9^2) per operator, dt + sin(t) dph per reflection; k8(1-k8)+k9(1-k9) >= 1/4).
* **RK2-DEG3: correct** (follows from RK2-DEG+ and RK2-TAIL3; tr|Y| = tail number checked on the synthetic models).

### 04:51 Remaining tail lemmas and consequences
* ref_bb_iv.cpp (interval arithmetic): RK2-TAIL2 PROVED for (3/4, 0.58), (2/3, 0.70), (7/12, 0.745); RK2-TAILSUM PROVED at 1.83 for the types
  (+,+), (+,-), (-,+), (-,-), (r,+), (+,r), (r,-), (-,r) and at 1.86 for (r,r) (5170978 boxes, 124 s). So the 'up to rounding' caveats of
  RK2-TAILSUM and RK2-DEF (ii) can be dropped.
* EXTRA, PROVED (interval arithmetic): RK2-TAIL3 with the threshold 0.55 instead of 7/12: (+,+) 130, (r,+) 724, (+,r) 724,
  (r,r) 3242828 boxes, target 1.0999 < 1.1, 75 s.
* **RK2-TAIL2: correct. RK2-TAILSUM: correct. RK2-D5C: correct. RK2-DEF: correct** (deductions re-derived).

### 04:52 Hunt for counterexamples and last checks
* ref_hunt.py (local optimisation over ALL tails, parametrised by k8, k9 and a complex contraction Q with tr(Lam Q) = -1/4): max-min of the three
  numbers 0.5236; max D_AC 0.565 for D_AB >= 3/4, 0.6666 for >= 2/3; max sum 7/4 (a value 1.75028 in the first run is an artifact of the
  constraint tolerance: the excess is < 2 sqrt|violation|). 7/4 is attained exactly at k8 = 0, k9 = 1/2, Q = 1 on block 8 plus |m9><m9|,
  where (D_AB, D_AC, D_BC) = (1/4, 3/4, 3/4). No violation of any claim.
* ref_misc.py: 1558686 random exact tails (constraint error 1.7e-16): max-min 0.467, sum <= 1.664, no violation of TAIL2/TAIL3/TAILSUM; error
  terms of the box bound: ratio <= 1 on 200000 random changes (sharp for projectors); RK2-56 (d): min q^2 = 0.1114 on a grid; RK2-POLAR (ii):
  eigenvalue 3/4 on planted classes to 8.9e-15.
* Agent's check scripts rerun (check_rk2, check_56, check_dual, check_degplus, check_mb, check_tail3, bb_control2, check_opt_tail): outputs as claimed.

## SUMMARY TABLE
| claim | verdict | remark |
|---|---|---|
| RK2-ID | correct | also the identities (e)-(j) of NOTES entry 2 |
| RK2-HALF | correct | tested on every context of the test realizations with ker E cap X' != 0 |
| RK2-RED | correct | cite SEV-HALF8 as Proposition 3.84(a) |
| RK2-DUAL | correct | equality for the (12,9) pair of H33 |
| RK2-DEG+ | correct | case analysis confirmed by exhaustive enumeration (j = 3: Fano planes on T), certificates in exact fractions |
| RK2-D5 | correct | |
| RK2-TAIL3 | correct | now PROVED in interval arithmetic (ref_bb_iv.cpp); holds also with 0.55 in place of 7/12 |
| RK2-TAIL2 | correct | PROVED in interval arithmetic |
| RK2-TAILSUM | correct | PROVED in interval arithmetic; no rounding caveat needed |
| RK2-DEG3 (main) | correct | rests on RK2-DEG+ and RK2-TAIL3 |
| RK2-D5C | correct | |
| RK2-DEF | correct | (ii) is exactly >= 0.52; (i) improves to def > 4/15 with the threshold 0.55 |
| RK2-POLAR | correct | |
| RK2-56 | correct | |
| RK2-56DEG | unverifiable | conjecture, no proof offered; not refereed beyond reading |
| RK2-NUM | unverifiable | numerical; values reproduced (0.5236 / 0.6666 / 7/4), 7/4 attained explicitly |
No claim with prefix R5- was submitted.
