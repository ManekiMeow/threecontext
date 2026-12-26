# Referee verdicts for direction d19e (round 9)

Start: Sat Dec 26 07:25:45 UTC 2026. Deadline: 08:25:45 UTC 2026-12-26 (60 minutes of working time).

Verdicts are appended as soon as they are reached.

## Setup (07:29 UTC)
Read CONTEXT2-9, the d19e NOTES.md (with its final report), and in exclusions/13: 3.83, 3.94, 3.100, 3.114, 3.115,
3.116. Claims to referee (status proved): D19E-MRANGE, D19E-B2, D19E-NB7, D19E-NBTHR, D19E-HSID, D19E-HSB, D19E-C0,
D19E-XB. Numerical claim D19E-SCAN: reproducibility only. D19E-N4-FIRSTORDER is a dead end (comment only).
No PRIOR- claims in the attack result.
Plan: re-derive every step by hand; my own independent checker (ref_checks.py: U' built as span{g_x : x != a}
minus the line psi - s_a g_a, i.e. not the attack's construction) on all 21 realizations of rlz.py; exact
(sympy / Fraction) checks of every elementary inequality and constant; my own scan of the scalar constraint system
behind NB7/NBTHR, to hunt for feasible points below the claimed thresholds; rerun the attack's scripts.

## Numerical check of the general identities (07:33 UTC)
ref_checks.py (log ref_checks.log), my own code, U' built by QR as span{g_x : x != a} minus the line psi - s_a g_a.
21 realizations, 1592 (X, a, Y) cases, 19850 y-instances (zero-probability y included), 5560 edges a ~ b with c_b > 0:
HSID err 1.6e-15, norm formula 9e-16, tau formula 8.9e-15 (2c_a/(1-c_a) for the 90 events of 10-contexts: 2.7e-15),
XB identity 2.1e-15, B2 formula 3e-16, general column identity 3.0e-15, C0 general form (beta = 0 and exact numerator,
57 instances incl. zero-probability z) 5.8e-16; all inequalities hold (min slacks between -2.8e-15 and -1e-16, rounding);
MRANGE on all 46080 subsets M of X - a for the 90 events of 10-contexts (min slack -2.8e-15).
Reproducibility remark: the attack's "at most 0.60 of the budget is used" holds only when zero-probability y are skipped
(0.6007, reproduced). Including them, the degenerate realizations (zero-probability event e in Y) use the budget
fully (ratio 1.0000, slack -2.5e-16): HSB is sharp, which is consistent (not a counterexample).
The attack's own scripts check_nb/check_hs/check_c0/check_c0g/check_xb were rerun: see below.

## Constants, elementary inequalities, scans (07:37 UTC)
ref_consts.py (log ref_consts.log; sympy exact factorizations + real-root isolation on [0, 1/9], Fractions, mpmath):
* NB7 k = 6 chain: (4-10c+6c^2) - (2-5c/2-c^2/8)^2 = -c^2(c^2+40c-16)/64 >= 0 on [0,1/9] (no root there);
  ((1-c)^2+3c^3)^2 - (1-4c+6c^2) = c^3(3c-2)(3c^2+4c-1) = c^3(2-11c+6c^2+9c^3) >= 0 (min 70/81 at c = 1/9);
  (1-c/2-9c^2/8-3c^3) - (1-3c/2) = c(8-9c-24c^2)/8 > 0; (1-3c/2)^2 - (1-3c) = 9c^2/4; (1-3c)^3 - (1-9c) = 27c^2(1-c).
  The attack's first version sqrt(1-4c+6c^2) <= (1-c)^2 is indeed false ((1-c)^4 - (1-4c+6c^2) = c^3(c-4) < 0), and
  the corrected chain is right. Grid min of L(4-6c) - (1 - c/2 - 9c^2/8 - 3c^3) on 10^4 points: 7.7e-12 (reproduced;
  this number is not in consts_nb.log, which prints a different quantity, but it is not needed: the chain is exact).
* dL/dR > 0; dL/dc_b has the sign of R - 1 (sympy derivative, sign analysed by hand).
* Thresholds: n=6 q >= (17-4sqrt13)/9 = 0.286421655; n=5 q >= (71-10sqrt46)/49 = 0.064830616; n=2 root s = 0.4922513,
  q = 0.242311337; n=3 closed form q = 0.058041240 (< 0.058223118 of 3.116(f)). R-bounds from MRANGE: k=1: R <= 2/(8-9c_a);
  k=2: R <= 4/(7-9c_a); k=4: R >= 8/5 - 18c_a/5; k=5: R >= 5/2 - 9c_a/2; k=6: R >= 4 - 6c_a. All as claimed.
* C0: K(1/25) = 91000/3249 = 28.0086, K(1/200) = 1582000/84681 = 18.6819, K(1/326) = 42217/2304 = 18.3234, K(0) = 160/9;
  d ln phi/d mu = -(1+mu)/(mu(1-mu)(1-3mu)) (same as the attack's form); K increasing (grid).
* XB: f(m) = (1-3m)^2/(4m), f' = (3m-1)(3m+1)/(4m^2); f(2/9) = 1/8; f(4/9-c) = (1/3-3c)^2/(16/9-4c) (identity);
  K'(1/25) = 20475/256 = 79.98, K'(1/200) = 1423800/36481 = 39.03, K'(1/326) = 3799530/100489 = 37.81, K'(0) = 36.
  NOTE: 39.03 and 37.81 are rounded DOWN to "39.0" and "37.8" in the claim (upper-bound constants; see XB verdict).
ref_scan.py (log ref_scan.log): my scan of the scalar system (c_b in (1e-6, 1/9], q in (0,1), m over the MRANGE interval,
3.83(b); S1 = |lambda| <= rho_1 as used by NB7/NBTHR, S2 = with the B2 second bound; NO lower bound on c_a):
  n=2: min q 0.2501 (>= 0.24231), S2 max c_b 0.0775 | n=3: 0.0596 | n=4: no constraint on q, S2 max c_a 0.0370 |
  n=5: 0.0702 (>= 0.06483), S2 max c_a 0.0322 | n=6: 0.3358 (S2 0.3363) (>= 0.28642), S2 max c_a 0.0264, c_b 0.0674 |
  n = 7..10: infeasible in S1 and S2.  No feasible point below any claimed threshold.
Reruns of the attack's scans (rerun_scan_nb.log, rerun_scan_nb2.log) reproduce D19E-SCAN exactly (n=2 0.2507/0.2509,
c_b <= 0.0776/0.0775; n=3 0.0612; n=4 c_a <= 0.0370; n=5 0.0718/0.0719, c_a <= 0.0321; n=6 0.3364, c_a <= 0.0264,
c_b <= 0.0675; n >= 7 none). Their slightly larger n=3, n=5 values come from their constraint c_a > 1/326 (Thm 3.94).

