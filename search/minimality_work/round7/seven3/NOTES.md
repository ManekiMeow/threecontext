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

### entry 2 (06:48 UTC) consequences of CD in the seven-plane case (PROVED) and two numerical dead ends
SEV3-COV (PROVED). Positive realization of (10,10,x), x in {10,11,12}, seven common trine planes (r = 1 or 2).
For a pair (W, X) with |W| = 10 let Cov_X(a) = {b in W - a : N_X(a), N_X(b) meet}, kappa_X(W) = max_a c(Cov_X(a)).
 (a) For every such pair some event of W shares X-neighbours with at least 3 other events of W (|Cov_X(a)| >= 3).
 (b) If |Cov_X(a)| <= 3 for all a in W, then D_WX > 15/16 (so by RK2-TAIL2, for (W,X) = (A,B): D_AC, D_BC <= 0.58).
 (c) At most one of the pairs (A,B), (A,C), (B,C) (bases A or B, A, B) has |Cov(a)| <= 3 for all a of its base.
 (d) General: D_WX > (3/4)(8/9 - kappa)/(1/9 + kappa), kappa = kappa_X(W) (content for kappa < 8/9).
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

### entry 3 (06:51 UTC) SEV3-KORTH: the Gram identity for ALL pairs as forms on C^3 (PROVED); PRIV (PROVED)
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
Check (07:06, check_korth.py / check_korth.log): the general form behind KORTH, <g_a|Pi_X|g_b> = sum over common
X-neighbours of (3s_a s_x + 2<Eg_a|g_x>)(3s_b s_x + 2<g_x|Eg_b>), holds on all 126 ordered context pairs of the test
realizations (edge formula on every edge to 3.9e-15, Gram identity to 6.1e-15); the seven-plane step Eg_a = E zeta_a has
no test realization.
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

### entry 5 (07:04 UTC) SEV3-ZB (PROVED, general), PRIV(iii), a trivial DD identity; correction of thresholds
CORRECTION: the referee proved RK2-TAIL3 with the threshold 0.54 (VERDICTS.md lines 83, 96), stronger than the 0.55 used
in entries 3-4 and in the first draft of the final report; everything below uses 0.54 (so def > 0.28, kappa > 0.4702).
SEV3-ZB. For any positive realization, contexts W != X, third context Z, z in Z, P = N_W(z), Q = N_X(z), O = Gram block
W x X, V = 2O - 2 s_W s_X^T and y = s_Q/|s_Q|:
   V^*V = I - s_X s_X^T + 4 Y^X_W   and   4 c(P) c(Q) + c(Q) = 1 + 4 y^* Y^X_W y - |(Vy) restricted to W - P|^2,
so 4 c(P)c(Q) + c(Q) <= 1 + 4 y^*Y^X_W y (and symmetrically with P, Q and W, X exchanged). With seven planes and |X| = 10,
y^*Y^X_W y <= max(h_1, h_2, 0); for an exact-trine pair 4c(P)c(Q) + max(c(P), c(Q)) <= 1.
Proof. O s_X = s_W and O^* s_W = s_X (psi = sum_x s_x g_x lies in S_X, and likewise in S_W). O^*O is Pi_X Pi_W Pi_X in the
X-basis, = I/4 + (3/4)s_X s_X^T + Y^X_W (definition of Y). Expand V^*V = 4O^*O - 4 s_X s_W^T O - 4 O^* s_W s_X^T
+ 4 s_X s_X^T = 4O^*O - 4 s_X s_X^T. For z in Z, O[P, Q] = 0 by triangle-freeness, so (Vy)_P = -2 s_P (s_Q^T y)
= -2 |s_Q| s_P, of squared norm 4c(P)c(Q); and |Vy|^2 = y^*V^*Vy = 1 - c(Q) + 4y^*Y^X_W y. QED
Check: check_zb.py / check_zb.log on all 21 test realizations incl. splits and degenerate splits, 1592 triples (W, X, z):
O s_X = s_W to 1.7e-15, V^*V identity to 4.3e-15, O[N_W(z), N_X(z)] = 0 to 4.1e-15, ZB identity to 6.9e-15; min slack
0.1006 (certified (11,11,16)).
Use and limit: with p_z = c(N_A(z)) >= c_z/|Pi_A g_z|^2 (Cauchy-Schwarz on s_z = sum_{N_A(z)} s_a O_az) and the
seven-plane Gram |Pi_A g_z|^2 = 1/4 + (3/4)c_z + xi_z^* H_CA xi_z, the typical values (c_z ~ 0.1, |xi_z|^2 ~ k/x,
lambda_min(H_CA) ~ -0.22 at SEV3-H0) give p_z, q_z ~ 0.36 and 4pq + p ~ 0.87 < 1: ZB alone does not exclude the
exact-trine pair (no contradiction; recorded as DEAD END 'cross-pair zero blocks').
PRIV(iii) (corollary). In an exact-trine pair of 10-event contexts some two events of W have >= 2 common X-neighbours: if
every pair had exactly one, every N_W(x) with |N_W(x)| >= 3 would be a private neighbourhood (PRIV(ii)), so all
|N_W(x)| <= 2 and the ten events of X would cover at most 10 < 45 pairs, against PRIV(i).
DD (trivial, recorded for completeness; check_dd.py / check_dd.log): two events of a context A with no common neighbour
in either other context satisfy <g_a|E|g_b> = -(3/2)s_a s_b (E = F - 3/2 - (3/2)P, F = sum of the three projections),
and (9/4)sum_DD c_a c_b + sum_a |E_aa|^2 <= |A| - 9 over 4. Checked on all 60 positive contexts (322 such pairs, identity to
1.9e-15). With seven planes it is the sum of the two D-edge relations: nothing new.

- 07:08 a last attempt: PRIV with a private TRIANGLE only (three events of N_W(x) pairwise covered only by x) forces
  v_i = (sqrt3/2)e^{it} on the triangle and sum_{x' != x}|O_ix'|^2 = 1/4 there, but the mass and norm equations of x then
  only give (s_x - (sqrt3/2)c(I))^2 <= c(J)(1/4 + (3/4)c_x - (3/4)c(I)) (J = rest of N_W(x)): no contradiction unless
  J is empty (= PRIV). Also: in an exact-trine pair L = G_N - w w^* is positive definite for N = N_W(x) != W
  (w^* G_N^{-1} w = 1 - 9c_x(1 - c(N))/(1 + 3c(N)) < 1), so at least |N_W(x)| other events of X meet N_W(x). Not used.

## FINAL REPORT (written 07:05-07:10 UTC; supersedes the first draft of 06:56)
TARGET NOT REACHED: seven common trine planes in (10,10,x), x in {10,11,12}, remain open (so rank one on a 10-event
context of (10,10,x) and the case r = 2, n_t = 7 remain open). Inputs used, all verified: Lemma 1.1, Cor 3.2, Cor 3.62,
Prop 3.75, Prop 3.82(a),(b), RK2-ID, RK2-DUAL, RK2-DEF, RK2-TAIL2, RK2-TAIL3 (threshold 0.54, referee, interval
arithmetic), RK2-TAILSUM (1.86). No unverified input, hence no PRIOR- claims.
PROVED
* SEV3-CD (entry 1): tr|Y| >= (3/4) s^T V s / ||P_s V P_s|| for Hermitian V supported on D_X-edges (any realization).
* SEV3-CDRATIO (entry 1): tr|Y| >= (3/4) sum_a c_a c(D(a)) / max_a (c_a + c(Cov(a))).
* SEV3-COV (entry 2): seven planes => (a) in every pair (W,X), |W| = 10, some event shares X-neighbours with >= 3 others;
  (b) all |Cov| <= 3 => D_WX > 15/16; (c) at most one pair is that dense; (d) D_WX > (3/4)(8/9 - kappa)/(1/9 + kappa).
* SEV3-KORTH (entry 3): rho_hat_a^*(sum_{x in N_X(a) cap N_X(b)} phi_hat_x phi_hat_x^* - H')rho_hat_b = (1/(4c_a))delta_ab.
* SEV3-PRIV (entries 3, 5): an exact-trine pair of 10-event contexts has empty D-graphs, no private neighbourhood of size
  >= 3, and a pair of events with >= 2 common neighbours on each side.
* SEV3-ZB (entry 5): 4c(N_W(z))c(N_X(z)) + c(N_X(z)) <= 1 + 4 y^*Y^X_W y for every third-context event z (general).
NUMERICAL: SEV3-H0 (tail with D_AB = 0 exactly, D_AC = D_BC = 0.5728), SEV3-PRANGE (P_AB in [-0.13, 0.557] at
D_AB <= 0.02), SEV3-MT (dim C_R = 2: m(0.1) = 0.616, m(0.25) = 0.661, m(t) = 2/3 for t >= 0.4; dim C_R = 3: m(0.1) = 0.616,
m(t) = 3/4 for t >= 0.25).
WHAT REMAINS (exact): a positive realization of (10,10,x), x <= 12, with seven common trine planes has a pair (W,X),
|W| = 10, with D_WX < 0.54 (RK2-TAIL3), def(W,X) > 0.28 (RK2-DUAL; both directions if |X| = 10), every CD bound < 0.54,
kappa_X(W) > 0.4702 (SEV3-COV(d); exact threshold 0.60667/1.29 = 0.470284), so an event of W sharing X-neighbours with >= 5 others; in every pair some event shares
neighbours with >= 3 others and at most one pair has all |Cov| <= 3 (SEV3-COV); plus RK2-DEG3, Cor 3.85, S2-DEG-C,
S2-SPARSE. By SEV3-H0 the tail data allow the deficient pair to be exact-trine (both D-graphs empty) with the other two
tail numbers 0.5728 > 0.54: what is left cannot be closed by D-edge bounds plus tail lemmas; it needs event-level
identities (KORTH, PRIV, ZB are the first ones) for pairs in which every two events share a neighbour.
DEAD ENDS: D-edge bounds + tail numbers (SEV3-H0); budget + covering for D-empty pairs (SEV3-PRANGE); a near-trine pair
forcing the other two tail numbers below 7/12 (SEV3-MT); PRIV under perturbation (for H != 0 the column relation needs only
eta_x ~ -0.045, which tails with tr|H| < 0.54 allow); CD for sparse D (no better than DUAL; every D-edge bound is 0 when
D is empty); cross-pair zero blocks via ZB (typical slack ~ 0.13); doubly-uncovered pairs (DD = sum of two D relations).
NEXT IDEAS: (1) exact-trine 10-10 pairs: U = 2O - s_W s_X^T is unitary with U = -s s^T on non-edges, every same-side pair
at distance 2, every neighbourhood of size >= 3 non-private (PRIV), third-context blocks with 4c(P)c(Q) + max c <= 1 (ZB):
look for a second identity (e.g. the multiply covered pairs carry K_C-orthogonality of rank <= 3, KORTH) to exclude it,
then perturb in H; (2) CD with the true tail frame Z: tr|H| >= (3/4)s^T V s/||Z^* V Z|| with H_B + H_C = P_L E P_L shared
by the two pairs with the same base (joint bound); (3) certify the two-pair max-min 2/3 (RK2-NUM) as a tail lemma: then
two pairs have def > 1/9; (4) a joint tail lemma for (D, P) of all three pairs with the row and column budgets of
S2-BUDGET; (5) ZB summed over z in C against sum_z c_z = 1 and Parseval of the C-tails xi_z (needs lambda_min(H_CA),
lambda_min(H_CB) both below about -0.3 on a common direction to bite).
FILES (search/minimality_work/round7/seven3/): NOTES.md; check_cd.py + check_cd.log (CD, CD-RATIO); check_korth.py +
check_korth.log (KORTH, general form); check_zb.py +
check_zb.log (ZB); check_dd.py + check_dd.log (DD); opt_h0.py, h0_point.py (SEV3-H0); opt_p.py + opt_p.log (SEV3-PRANGE);
opt_mt.py + opt_mt.log (SEV3-MT).
END 07:10 UTC (deadline 07:39; stopped early to leave time for the return).
- 07:08 final report complete; returning the CLAIMS structure (StructuredOutput).
