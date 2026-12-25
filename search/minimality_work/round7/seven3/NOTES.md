# seven3 NOTES

Start: Fri Dec 25 06:29:24 UTC 2026
Deadline (70 min working time): 07:39:24 UTC 2026-12-25

Direction: close seven planes in (10,10,x), x in {10,11,12}.

## Log
- 06:29 started; read CONTEXT2-7, exclusions/13 (3.52-3.85), round6 rank2 NOTES + VERDICTS, seven2 NOTES + VERDICTS.
- 06:47 orientation. The obstruction: RK2-DUAL uses only D_X-edges and the Schur test; a deficient pair has a sparse D_X.
  Plan: (1) sharpen DUAL to the exact D-edge bound (trace-norm duality: star packings instead of matchings; with Y s = 0 and
  rank Y <= 2 when D is dense); (2) find a cross-pair trade-off (triangle-freeness: a dense A-B support forces small
  C-neighbourhoods); (3) per-event structure of the deficient set via POLAR.

### entry 1 (06:41 UTC) CD (compressed dual) and CD-RATIO: PROVED (general), checked
CD. Any realization, any contexts W != X (any sizes), all c_W > 0; Y = Pi_W Pi_X Pi_W - Pi_W/4 - (3/4)P written in the
W-basis (Y_ab = <g_a|Y|g_b>), s = (s_a), P_s = I - s s^T, D = D_X (a ~ b iff N_X(a), N_X(b) disjoint). For every real
symmetric V supported on D-edges with P_s V P_s != 0:   tr|Y| >= (3/4) s^T V s / ||P_s V P_s||.
Proof. Y_ab = <g_a|Pi_X|g_b> - (3/4)s_a s_b = -(3/4)s_a s_b on D-edges (no common X-neighbour), so tr(VY) = -(3/4)s^T V s.
Y psi = 0 gives Y s = 0, so Y = P_s Y P_s and tr(VY) = tr((P_s V P_s) Y); |tr(MY)| <= ||M|| tr|Y|. QED
CD-RATIO (V = (s s^T) o A_D): tr|Y| >= (3/4) sum_a c_a c(D(a)) / max_a [c_a + c(Cov(a))], Cov(a) = W - D(a) - {a}.
Proof. P_s V P_s = -P_s (diag(c) + C_cov) P_s with C_cov = (s s^T) o A_cov (since P_s s = 0); the matrix diag(c) + C_cov is
entrywise >= 0 and maps s to (s_a (c_a + c(Cov(a))))_a, so by the Schur test its norm is <= max_a (c_a + c(Cov(a))).
s^T V s = sum_a c_a c(D(a)). QED
Check (check_cd.py): all 120 ordered pairs of the 21+ test realizations (86 with D-edges): Y s = 0 to 1.9e-15, D-edge
entries to 1.6e-15; CD for V = (ss^T) o A_D and 30 random V per pair: min slack 8.5e-15 (EQUALITY attained: H33-type
pairs, bound 2.25 = tr|Y|, where the plain-norm bound gives 0.75); CD-RATIO min slack 1.3e-14.
Compared with RK2-DUAL (Schur test, (3/4)(1 - def) <= 3/4 always), CD is unbounded for dense D (e.g. D = K_10 gives
(3/4)*9): it is the right tool for DENSE D-graphs; for sparse D (the deficient pair) it is no better than DUAL.

### entry 2 (06:53 UTC) consequences of CD in the seven-plane case (PROVED) and two numerical dead ends
SEV3-COV (PROVED). Positive realization of (10,10,x), x in {10,11,12}, seven common trine planes (r = 1 or 2).
For a pair (W, X) with |W| = 10 let Cov_X(a) = {b in W - a : N_X(a), N_X(b) meet}, kappa_X(W) = max_a c(Cov_X(a)).
 (a) For every such pair some event of W shares X-neighbours with at least 3 other events of W (|Cov_X(a)| >= 3).
 (b) If |Cov_X(a)| <= 3 for all a in W, then D_WX > 15/16 (so by RK2-TAIL2, for (W,X) = (A,B): D_AC, D_BC <= 0.58).
 (c) At most one of the pairs (A,B), (A,C), (B,C) (bases A or B, A, B) has |Cov(a)| <= 3 for all a of its base.
 (d) General: D_WX > (3/4)(8/9 - kappa)/(1/9 + kappa), kappa = kappa_X(W).
Proof. tr|Y_X^W| = D_WX = |kappa_8^2 - 1/4| + |kappa_9^2 - 1/4| (seven cosines 1/2, RK2-DEG3 proof) < 3/2 since the two
tail cosines lie in (0,1) (Cor 3.62). No event is rigid (Cor 3.2), so c_a < 1/9 and sum_a c_a^2 < 1/9. CD-RATIO:
numerator sum_a c_a c(D(a)) = 1 - sum c_a^2 - sum_a c_a c(Cov(a)) > 8/9 - kappa, denominator max_a(c_a + c(Cov(a)))
< 1/9 + kappa: this is (d). |Cov(a)| <= 2 for all a gives kappa < 2/9 and D_WX > (3/4)(6/9)/(3/9) = 3/2: (a).
|Cov(a)| <= 3 gives kappa < 3/9 and D_WX > (3/4)(5/9)/(4/9) = 15/16: (b); two such pairs give a sum > 15/8 = 1.875 > 1.86,
against RK2-TAILSUM: (c). QED
[(d) at kappa = 4/9 gives 0.6 < 3/4 = RK2-D5: CD only beats RK2-DUAL for dense D-graphs.]
DEAD END 1 (NUMERICAL, opt_h0.py): tails with H_AB = 0 (both tail cosines of (A,B) equal to 1/2, i.e. nine cosines 1/2,
D_B^A = D_A^B = empty forced) satisfying the triple constraint reach min(D_AC, D_BC) = 0.5728 > 0.54 (complex, dim R = 6,
dim C_R = 2). So NO argument that uses only D-edge entries plus tail numbers can close seven planes: a pair in which every
two events share a neighbour (in both directions) must be excluded with event-level information.
DEAD END 2 (NUMERICAL, opt_p.py/opt_p.log): the budget number P_AB (S2-BUDGET; a tail quantity here) ranges over
[-0.13, 0.557] already for D_AB <= 0.02 (and [-0.19, 1.21] for D_AB <= 0.54). With P = 0.557 the row/column budgets
sum_x c_x 6xi_x/(6 - xi_x) <= P admit covering patterns with column degrees six 4's and four 3's (sum C(n,2) = 48 >= 45),
so budget + covering does not exclude a D-empty pair either (an all-4 pattern would need P >= g(0.6) = 0.667 by convexity).
