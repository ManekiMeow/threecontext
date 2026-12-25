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

### entry 3 (07:05 UTC) SEV3-KORTH: the Gram identity for ALL pairs as forms on C^3 (PROVED); PRIV (PROVED)
Setting: positive realization, W a 10-event context with seven common trine planes (r = 1 or 2, n_t = 7), X another
context, W_R = S_W cap R (dim 2), zeta_a = P_{W_R} g_a, H = P_{W_R} Pi_X P_{W_R} - P_{W_R}/4 (2x2 on W_R; Y_X^W = H, seven
cosines 1/2), rho_hat_a = (1, zeta_a/s_a) in C^3, phi_hat_x = (3 s_x, 2 P_{W_R} E g_x), H' = (3/4) (+) H.
KORTH. For a != b in W:  rho_hat_a^* ( sum_{x in N_X(a) cap N_X(b)} phi_hat_x phi_hat_x^* - H' ) rho_hat_b = 0,
and for a = b the left side is 1/(4c_a).
Proof. Edge formula (Prop 3.75(b) / RK2-ID(e)): O_ax = <g_a|g_x> = 3s_a s_x + 2<E g_a|g_x> = s_a rho_hat_a^* phi_hat_x
(E g_a = E zeta_a, E = 0 on psi and the trine planes, R reduces E). <g_a|Pi_X|g_b> = sum over common X-neighbours of
O_ax conj(O_bx), and by the seven cosines 1/2 (RK2-ID(b) for r = 2, Prop 3.75(a) for r = 1, where H = H_X of 3.78(e))
<g_a|Pi_X|g_b> = (1/4)delta_ab + (3/4)s_a s_b + zeta_a^* H zeta_b = (1/4)delta_ab + s_a s_b rho_hat_a^* H' rho_hat_b. QED
So uncovered pairs (D-edges) are H'-orthogonal (RK2-POLAR(0)), and a pair covered exactly by C is orthogonal for
K_C = sum_{x in C} phi_hat phi_hat^* - H'.  PRIVATE NEIGHBOURHOODS: if every pair of N = N_W(x) has x as its only common
X-neighbour, the points rho_hat_i (i in N) are pairwise K_x-orthogonal, so at most rank K_x <= 3 of them are
K_x-non-isotropic (a diagonal nonsingular K-Gram matrix of vectors of C^3 has size <= 3); K_x-isotropic means
sum_{x' in N_X(i) - x} |<g_i|g_x'>|^2 = 1/4.
PRIV (exact-trine pairs). Let W, X be 10-event contexts of a positive realization with S_W cap S_X = C psi and all nine
principal cosines of (W', X') equal to 1/2 (in the seven-plane case: H_WX = 0). Then (i) every two events of W share an
X-neighbour and vice versa; (ii) no x in X with |N_W(x)| >= 3 covers all pairs of N_W(x) privately.
Proof. Both compressions Y_X^W, Y_W^X vanish (eigenvalues kappa^2 - 1/4; nine blocks, no sectors as |W| = |X| = 10), so
O O^* = I/4 + (3/4)s_W s_W^T and O^* O = I/4 + (3/4)s_X s_X^T: off-diagonal entries (3/4)s s' != 0 give (i). (ii): put
v_i = O_ix/s_i; privacy gives v_i conj(v_j) = 3/4 for i != j in N; with |N| >= 3, |v_i|^2 = (3/4)(3/4)/(3/4) and equal
phases, v_i = (sqrt3/2)e^{it}. Mass: sum_N c_i v_i = s_x > 0 gives e^{it} = 1 and f_W(x) = 2s_x/sqrt3. Column norm:
sum_N c_i|v_i|^2 = ||Pi_W g_x||^2 = 1/4 + (3/4)c_x, i.e. (sqrt3/2)s_x = 1/4 + (3/4)c_x, i.e. (sqrt3 s_x - 1)^2 = 0,
c_x = 1/3 > 1/9 (Lemma 1.1). Contradiction. QED
(Status of the inputs: edge formula and the seven-cosine Gram form are verified results; PRIV uses only Lemma 1.1,
S_W cap S_X = C psi and the two Gram forms. No realization has such a pair, so PRIV has no event-level test.)

### entry 4 (06:56 UTC) numerical guidance (h0_point.py, opt_mt.py/opt_mt.log)
* h0_point.py: an explicit complex tail (dim R = 6, dim C_R = 2) with squared tail cosines (A,B) = (1/4, 1/4) EXACTLY
  (D_AB = 0, nine cosines 1/2), (A,C) = (B,C) = (0.598911, 0.026089), D_AC = D_BC = 0.5728, triple constraint 1.5e-11.
  [0.5728 > 0.55 (the verified TAIL3 threshold) but < 7/12: in this configuration RK2-DEG+ would force a cross-degree
  >= 4 in (A,C) and (B,C), and RK2-DUAL def(A,C), def(B,C) >= 0.236.]
* opt_mt.py: m(t) = max min(D_AC, D_BC) over tails with D_AB <= t (local, 10 starts): t = 0.1: 0.616; 0.25: 0.661;
  0.4 and 0.54: 0.6666 (dim C_R = 2); for dim C_R = 3: t = 0.1: 0.616, t = 0.25, 0.4, 0.54: 0.7500 (CORRECTION written
  06:57: an earlier version of this line said 'same for dim C_R = 3'; that was written before the k = 3 runs finished).
  So a near-trine pair does NOT push the other two tail numbers below 7/12 (except possibly at t = 0 exactly). Not a
  usable route.

## FINAL REPORT (written 06:56-06:58 UTC)
TARGET NOT REACHED: seven common trine planes in (10,10,x), x in {10,11,12}, remain open (so rank one on a 10-event
context of (10,10,x) and the case r = 2, n_t = 7 remain open). Inputs used, all verified: Lemma 1.1, Cor 3.2, Cor 3.62,
Prop 3.75, RK2-ID, RK2-DUAL, RK2-DEF, RK2-TAIL2, RK2-TAIL3 (threshold 0.55, referee), RK2-TAILSUM (1.86). No unverified
input, hence no PRIOR- claims.
PROVED
* SEV3-CD (entry 1): tr|Y| >= (3/4) s^T V s / ||P_s V P_s|| for V supported on D_X-edges (any realization, any sizes).
* SEV3-CDRATIO (entry 1): tr|Y| >= (3/4) sum_a c_a c(D(a)) / max_a (c_a + c(Cov(a))).
* SEV3-COV (entry 2): seven planes => (a) in every pair (W,X), |W| = 10, some event shares X-neighbours with >= 3 others;
  (b) all |Cov| <= 3 => D_WX > 15/16; (c) at most one pair is that dense; (d) D_WX > (3/4)(8/9 - kappa)/(1/9 + kappa).
* SEV3-KORTH (entry 3): rho_hat_a^*(sum_{x in N_X(a) cap N_X(b)} phi_hat_x phi_hat_x^* - H')rho_hat_b = 0 (a != b): every pair
  of events of a 10-event context with seven planes is orthogonal for the form of its common neighbourhood; private
  neighbourhoods have at most three non-isotropic points.
* SEV3-PRIV (entry 3): a pair of 10-event contexts with nine principal cosines 1/2 has empty D-graphs and no private
  neighbourhood of size >= 3.
NUMERICAL: SEV3-H0 (tail with D_AB = 0, D_AC = D_BC = 0.5728), SEV3-PRANGE (P_AB in [-0.13, 0.557] at D_AB <= 0.02),
SEV3-MT (dim C_R = 2: m(0.1) = 0.616, m(0.25) = 0.661, m(t) = 2/3 for t >= 0.4; dim C_R = 3: m(0.1) = 0.616,
m(t) = 3/4 for t >= 0.25).
WHAT REMAINS (exact): a positive realization of (10,10,x), x <= 12, with seven common trine planes must have a pair (W,X),
|W| = 10, with D_WX < 0.55, def(W,X) > 0.2667 (both directions if |X| = 10) and kappa_X(W) > 0.4658 [SEV3-COV(d)]: a
D_X-independent I subset W with |I| >= |N_D(I)| + 2, |N_D(I)| <= 4, each event of I sharing X-neighbours with >= 5 others;
also some cross-degree >= 4 (RK2-DEG3); for r = 1 a B-C degree >= 4 (Cor 3.85), S2-DEG-C, S2-SPARSE; in every pair some
event shares neighbours with >= 3 others, and at most one pair has all |Cov| <= 3. By SEV3-H0 the tail data allow the
deficient pair to have BOTH D-graphs empty with the other two tail numbers 0.5728 > 0.55: what is left cannot be closed by
D-edge bounds plus tail lemmas; it needs event-level identities for pairs in which every two events share a neighbour.
DEAD ENDS: D-edge bounds + tail numbers (SEV3-H0); budget + covering for D-empty pairs (SEV3-PRANGE); near-trine pair
forcing the other two tail numbers below 7/12 (SEV3-MT); PRIV under perturbation (for H != 0 the column relation needs only
eta_x ~ -0.045, which tails with tr|H| < 0.55 allow); CD for sparse D (no better than DUAL; for D = empty every D-edge
bound is 0).
NEXT IDEAS: (1) KORTH + intersecting-family combinatorics for D-sparse near-trine pairs (if every pair is covered once
in both directions the supports form a linear space with 10 points and 10 lines, so by de Bruijn-Erdos a near-pencil
(degrees 9 and 2): try Prop 3.82(b), 3.83 there; multiply covered pairs carry forms K_C of rank <= 3); (2) exclude the
exact-trine (10,10) pair: U = 2O - s_W s_X^T is unitary, U = -s s^T on non-edges, third-context zero blocks are rank-one
blocks of U (c(P)c(Q) <= 1/4 for the partial isometry U - s_W s_X^T); then perturb in H; (3) CD with the true tail frame
Z: tr|H| >= (3/4)s^T V s/||Z^* V Z||, Z common to the two pairs with the same base and H_Y + H_Z = P_L E P_L (joint bound
for two pairs); (4) certify the two-pair max-min 2/3 (RK2-NUM) as a tail lemma: then two pairs have def > 1/9;
(5) a joint tail lemma for (D, P) of all three pairs with the row and column budgets of S2-BUDGET.
FILES: NOTES.md, check_cd.py (checks of CD, CD-RATIO), opt_h0.py, h0_point.py (SEV3-H0), opt_p.py + opt_p.log
(SEV3-PRANGE), opt_mt.py + opt_mt.log (SEV3-MT), all in search/minimality_work/round7/seven3/.
END 06:58 UTC (exploration stopped early; deadline 07:39).
