# Referee verdicts: direction seven9 (round 9)

Start: 2026-12-26 07:11:55 UTC. Deadline: 2026-12-26 08:11:55 UTC (60 minutes).

Verdicts are appended as they are reached. Each entry has: claim id, verdict, and the reasons.

## Reproducibility of the attack's programs (07:17-07:18 UTC)
All four scripts of round9/seven9 were re-run unchanged and reproduce the numbers quoted in the claims:
check_trine9.py (600 models, all errors <= 8.6e-15), check_types9.py (0 violations; 13/160; 12/7; 3/32; 9/176;
749/992; -1.89e-8), check_budget9.py (<= 6.5e-15; max(Delta_BC - 3/16, a - 1/4) = -3.3e-5), check_d20q.py (ratio 1 to
4e-14; Delta_BC - 16rho^4 det = -1.44e-4).

## Independent model check (ref_models.py, log ref_models.log; 07:19 UTC)
800 COMPLEX models (400 with d = 19, 400 with d = 20), embedded by a Haar unitary, with random phases on all frame
vectors. The hypotheses are verified from the projectors: orthonormal frames, nine (B,C) cosines = 1/2 (1.1e-15),
rank of E on S_A = 1, kappa_B != 0 (so n_t = 7), tr(Pi_A Pi_B Pi_C) = 0 (2.9e-15). All S9 quantities are computed
intrinsically, not from the construction parameters: l from the SVD of E Pi_A; W3 as the 1/2-eigenspace of
Pi_B' + Pi_C'; e as W3 minus (W3 cap A'); f as W minus (B' + C'); b' = 2 Pi_B e, c' = 2 Pi_C e;
a = (4/3)||P_U(Pi_B - Pi_C)l||^2. Every identity of S9-EFORM, S9-TAIL, S9-DET and the subspace part of S9-ROW holds
to <= 1.3e-14. Every inequality holds: Delta_BC <= 3/16, a <= 1/4, Delta_BC <= 3a rho^2 (strict in d = 20: max -4.5e-4),
theta in (1/4, 1/2) in d = 19. Random complex orthonormal bases of S_B and S_C, with u := 4||Eg||^2, give
u = 4rho^2|P_L2 g|^2 (4.4e-15), 4|<g|Eh>|^2 <= u u'/(4rho^2) (max -3.6e-9), the Cauchy-Binet identity (1.8e-16),
Delta_BC <= Q_X (max -0.18) and Q_X <= delta - delta^2/2.

## S9-EFORM: CORRECT (07:20 UTC)
Every step was re-derived.
- Nine cosines 1/2 give orthogonal planes P_j = span(u_j, v_j) with <u_j|v_j> = 1/2. The three lines u, v, w = u - v
  are at 60 degrees (|w| = 1, <u|w> = 1/2, <v|w> = -1/2). So Pi_B' + Pi_C' + P_W3 = (3/2)P_{B'+C'}. W3 is intrinsic:
  it is the 1/2-eigenspace of Pi_B' + Pi_C'.
- The third lines w_j are as claimed:
  - T_k: the A-line, once v_k is chosen so that <u_k|v_k> = +1/2.
  - N: m = y_N + z_N.
  - M: e = b' + c', using <b'|c'> = -1/2 after the rephasing of 3.97(d). That rephasing is the same as beta_C > 0,
    because <b'|c'>beta_C = -tau < 0.
- A' = V8 (+) Cl, so E|_W = Pi_A' + Pi_B' + Pi_C' - 3/2 = ll* - ee* - (3/2)P_{W-(B'+C')}. The last space has
  dimension d - 19 when the events span C^d; that is the standing reduction behind d in {19, 20} in 3.78(a).
- Spot checks against the known formulas:
  - Em = 0 (3.97(a)).
  - E y_N = (sqrt3/2)alpha l.
  - E b' = beta l - e/2 = beta l + (P_{C_1} - 1/2)b' (3.78(f)).
- (a)-(d) follow as stated:
  - trace 0, det -(1 - t^2), so E'^2 = rho^2 P_L2;
  - Lemma 1.1 gives u = 4rho^2|P_L2 g|^2;
  - |<P g_b|E' P g_c>| <= rho|P g_b||P g_c|;
  - in d = 19, t^2 = 3/4.
- Numerically confirmed on 800 complex models (see above).

## S9-TAIL: CORRECT (07:20 UTC)
- (i) l is orthogonal to T_k and to m. Its components are alpha on n_8 = phat, t on e, sigma on n_9, phi on f, and
  (w_j, n_j) is an orthonormal basis of P_j.
- 3.97(d) with nu_BC = 1/4 gives beta_B beta_C = 3a/4, hence t^2 = 3(a + sigma^2) and t^2 + 3phi^2/4 = 3/4.
- The Gram determinant from 3.97(d) is 3/4 - (3/2)a - beta_B^2 - beta_C^2 = 3/4 - t^2. (I recomputed the real 3x3
  determinant directly.)
- (ii) nu_B = 3a/4 + beta_B^2 = t beta_B, and likewise nu_C = t beta_C.
- (iii) The expansion tr(Pi_B E' Pi_C E') = nu_B nu_C - beta_B beta_C/2 + 1/16 checks term by term. It uses
  Pi_B e = b'/2, Pi_C e = c'/2 and <e|Pi_X e> = 1/4.
- With 2Re tr(Pi_B Pi_C E) = 1/4, this gives Delta_BC = 4nu_B nu_C - 3a/2 = 3a(t^2 - 1/2). This agrees with
  3.97(c), and tau = beta_C/2 gives the AB and AC formulas.
- (iv) theta_AB = sqrt((nu_B - 1/4)^2 + 3a/4): the compression [[nu_B - 1/4, k/2], [k/2, 0]] with k^2 = 3a/4 has
  eigenvalues of opposite sign (3.75(g), 3.78(d)). The algebra for 13/64 + 3sigma(1 - sigma)/16 is right. a > 0
  gives |sigma| < 1/2, so sigma(1 - sigma) lies in (-3/4, 1/4).
- tr|Theta_AB| = tr|Theta_BA| holds because both frames have dimension 9.
- 3.89(b) needs positivity, which is assumed. It gives def > 1 - (4/3)theta > 1/3.
- Numerics: every identity holds to <= 1.3e-14; theta_AB = sqrt((nu_B - 1/4)^2 + 3a/4) holds with theta_AB computed
  from the principal cosines.

## S9-DET: CORRECT (07:21 UTC)
- The entries of Omega'_B in the basis (e, l~) re-derived:
  - <l~|Pi_B e> = (beta_B - t/2)/(2rho) = sqrt3 sigma/(4rho);
  - <l~|Pi_B l~> = (nu_B - t beta_B + t^2/4)/rho^2 = t^2/(4rho^2).
- Hence tr = 1/(4rho^2) and det = 3a/(16rho^2). The same holds for C, with the sign of sigma flipped.
- Delta_BC = 3a(1/2 - rho^2) <= 3a rho^2 iff rho^2 >= 1/4, with equality iff phi = 0 iff d = 19 (a > 0).
- Cauchy-Binet holds because Omega'_X = sum_x d_x d_x*, and |d_x|^2 = u_x/(4rho^2).
- Q_X <= (1 - delta)delta + delta^2/2 uses u >= 0 and sum_X u = 1.
- For complex d_x, "sin^2(angle)" should be read as 1 - |<d|d'>|^2/(|d|^2|d'|^2). This is notation only.
- Numerically confirmed, including the d = 20 strictness and Delta_BC <= Q_X for random complex bases.

## S9-CS10: CORRECT (07:21 UTC)
- x in N_X(z) and y in N_Y(z) cannot be adjacent: triangle-freeness. So <g_x|g_y> = 0 and Y_XY[P, Q] = 0.
- 3.110(a) gives Y_XY[P,:] Y_XY[P,:]^dagger = I_P/4 + (3/4)s_P s_P^T, which is positive definite of rank |P|. Its
  rank is at most the number of non-zero columns, which is at most 10 - |Q|.
- In the sub-case, (B, C) satisfies the hypotheses of 3.110:
  - x = 10;
  - positivity;
  - S_B cap S_C = C psi (Cor. 3.56 / 3.62);
  - nine cosines 1/2 (3.84(b) with nu_BC = 1/4).
- No numerical test is possible: there is no exact-trine realization. The statement is short and complete.

## S9-ROW: CORRECT (07:22 UTC)
- 3.91(a) holds in any realization.
- With ||Pi_B g_c||^2 = (Y^dagger Y)_cc = 1/4 + 3c_c/4 (3.110(a); equivalently Theta_CB = 0):
  3c_c(1 - 3f_B(c)) = u_c/4 - eps_c.
- With 9f_B(c) = n_c - U_c and 3c_c = p_c/3, this gives t_c = 9eps_c - 9u_c/4. The same holds for b against C.
- eps_x <= u_x U_x by S9-EFORM(c).
- The two sums of eps are equal because E is Hermitian.
- eps_tot <= 4 sum_{b,c}|<g_b|Eg_c>|^2 = 4tr(Pi_B E Pi_C E) = Delta_BC + 2Re tr(Pi_B Pi_C E). Then
  2Re tr(Pi_B Pi_C E) = sum_b(||Pi_C g_b||^2 - 3c_b) + 2Re tr(Pi_A Pi_B Pi_C) = 1/4 + 0. The trace vanishes by
  triangle-freeness. (In general this trace is tr(Pi_B Pi_C) - 3 = 13/4 - 3.)
- Hence sum t = 9eps_tot - 9/4 <= 9Delta_BC <= 27/16.
- Numerically confirmed (subspace parts): 2Re tr(Pi_B Pi_C E) = 1/4 and 4tr(Pi_B E Pi_C E) = 1/4 + Delta_BC to
  8.7e-15. Also ||Pi_C g||^2 = 1/4 + 3|<psi|g>|^2/4 for random complex g in S_B.
- The event-level identity cannot be tested: there is no exact-trine realization. Its inputs (3.91(a), 3.110(a))
  are proved statements.

## General-realization ingredients on the 21 test realizations (ref_realizations.py, log ref_realizations.log; 07:22)
No test realization contains an exact-trine pair, so the exact-trine forms cannot be tested there. I tested the
general forms instead, over 1598 (event, ordered pair) instances: H33, the blow-ups, the certified examples, the
complex and degenerate ones, and the splits from rlz.py.
- (G1) The general row identity with a Theta term holds to 4.6e-14:
  p_y(n_y - 3 - U_y) = 9eps_y - 9u_y/4 - 9<g_y|Theta_YX|g_y>.
  S9-ROW is its Theta = 0 case.
- (G2) 2Re tr(Pi_X Pi_Y E) = tr(Pi_X Pi_Y) - 3 holds to 1e-14.
- (G3) tr(Pi_A Pi_B Pi_C) = 0 holds.
- (G4) The general form of the counting identity of S9-SCORE(a) holds to 1.4e-13:
  sum_y t_y = 9 - 4(|X| - 9) + sum p e - sum u e + W.
- (G5) sum eps_Y = sum eps_X holds.
- For information: the product bound 4|<g_x|Eg_y>|^2 <= u_x u_y FAILS on 20 of 5572 edges of general realizations.
  So it really depends on the exact-trine form E = E' on S_B u S_C, and the attack used it only there.

## S9-TYPES: CORRECT (07:23 UTC)
- Every inequality re-derived from t = 9eps - 9u/4 with eps in [0, uU], p > 0 (positivity) and 0 <= U <= 1.
- Exact symbolic re-derivation (ref_exact.py, sympy):
  - gamma(n,u) = ((1-u)(n-3) + 9u/4)/(1+8u);
  - the thresholds gamma = 1 at u = 4/31, 8/35, 20/47, 8/17 for n = 5, 6, 9, 10;
  - n <= 2 gives 4/13, and n = 1 gives 8/17;
  - gamma(3,u) = 9u/(4(1+8u)) and gamma(4,u) = g(u) = 5/32 + 27/(8(4+32u));
  - g'' = 108/(8u+1)^3 > 0 and g' < 0;
  - u_x >= 4u_y/(9 + 4u_y).

## S9-DEG3: FIXABLE GAP (numerical remark only; the proved bound u > 1/5 is correct) (07:23 UTC)
- The proof is correct:
  - covering at c (3.110(b)) forces three degree-4 neighbours whose sets N(b) - {c} partition C - {c};
  - sum U_b = 1 + 2u_c;
  - Jensen applies, because g is convex and decreasing and the mean of u_b is <= 3u_c/(4(1-u_c));
  - phi(u) = 3g(3u/(4(1-u))) - 1 - 2u = (32 - 115u - 160u^2)/(16(1+5u)) is strictly decreasing, and
    phi(1/5) = 13/160 exactly.
- Error: the parenthetical "(the exact threshold is about 0.2148)" is wrong in the third decimal. phi vanishes at
  u0 = (sqrt(33705) - 115)/320 = 0.214341. The argument proves u_c >= u0, not u_c > 0.2148. The random test
  (ref_deg3_rand.py) shows the bound is attained at u_c = u0 with three equal u_b.
- Corrected statement: "... has u_x > 1/5; more precisely u_x >= (sqrt(33705) - 115)/320 = 0.21434."
  Nothing downstream uses 0.2148.

## S9-LIGHT: CORRECT (07:23 UTC)
- 16/295 < 4/31 and 16/295 < 4/13, so n is 3 or 4.
- eta(16/295) = 4/31 exactly (ref_exact.py), and eta is increasing. So a light degree-3 event has U < 4/31, its
  neighbours have u < 4/31 and hence degree <= 4, and S9-DEG3 gives u > 1/5, a contradiction.
- g(4/31) = 4/7 exactly. The stated bound g(u_x) > g(4/31) is correct; it is weaker than g(u_x) > g(16/295).

## S9-SCORE: CORRECT (07:24 UTC)
- (a) Re-derived:
  - sum_c p_c(1 - U_c) = 9 - sum_c U_c + W;
  - sum_c U_c = sum_b u_b n_b = 4 + sum_b u_b e_b;
  - the two left sides agree because sum_b e_b = sum_c e_c;
  - 5 - 27/16 = 53/16.
- (b) Adding the two forms gives 10 + sum (1 - 2u)e + 2W = 18eps_tot - 9/2. Then 29/2 - 18/4 = 10 and
  10 - 27/8 = 53/8 (exact).
- (c) W = sum_b u_b U_b >= sum_b u_b gamma+(n_b, u_b), then split by degree. Checked term by term.
- The general (any context sizes) form of the identity in (a) was verified numerically on the 21 realizations
  (G4 above).

## S9-B4: CORRECT (07:24 UTC)
Suppose all B-degrees are <= 4. Then:
- sum_b u_b e_b <= 0, so sum_c p_c(4 - n_c) >= 53/16 + W >= 53/16;
- covering gives n_c >= 3, because 9 <= sum_{b in N(c)}(n_b - 1) <= 3n_c;
- degree-3 C-events have u > 1/5 (S9-DEG3 applies, because all B-degrees are <= 4), so there are at most four of
  them;
- so sum p_c(4 - n_c) <= sum_{deg 3}(1 - u_c) < 16/5 < 53/16.
The C side is symmetric, using the second form of (a); covering of B comes from 3.110(b). Every input is a verified
statement or a claim above. There is no event-level test, because no exact-trine realization exists.

## S9-34: CORRECT (07:24 UTC)
- It is immediate from S9-B4.
- The alternative direct proof was also checked:
  - 3.91(g) applies with X = B, Y = C and e = 0 (3.110(b)), so k >= 6;
  - n_b >= 3 by covering, so B also has degrees in {3,4} with k degree-4 events;
  - sum_c t_c = k - 5 + M3_B + M3_C + W <= 27/16 forces k = 6;
  - then 1 + M3_B + M3_C > 1 + 8/5 > 27/16.

## S9-HUB: CORRECT (07:25 UTC)
- Step 1: every b != b* has u_b <= delta_B <= 1/64 < 16/295, so it is light. Hence it has degree 4 and C-mass
  outside N(b) at most kappa(1/64) = 3/32 < 1/10 <= u_{c*}. So c* lies in N(b) for every b != b*, n_{c*} >= 9 and
  t_{c*} >= 5delta_C.
- Step 2: (11/4)delta_C <= 9Q_B <= 9delta_B, so delta_C <= 9/176 < 16/295.
- Step 3: every c != c* is light with U_c >= 749/992 > delta_B, so b* lies in N(c). The masses outside the
  neighbourhoods are:
  - sum_{c != c*}(1 - U_c) = 9 - (9u_{b*} + 3delta_B) = 6delta_B;
  - symmetrically, sum_{b != b*}(1 - U_b) = 6delta_C. This uses N(c*) containing B - b*.
  With p >= 1 - delta, this gives the two budgets as stated.
- Adding the budgets: rhs - lhs = -2(dB + dC) + 12dBdC - (9/2)(dB^2 + dC^2), and
  3dBdC - [12dBdC - (9/2)(dB^2 + dC^2)] = (9/2)(dB - dC)^2 >= 0 (sympy). So 2(dB + dC) <= 3dBdC, which is impossible
  for 0 < dB, dC <= 1.
- All constants were checked exactly in ref_exact.py: 3/32, 9/176, 749/992, 36/11.

## SUMMARY (written 07:25 UTC, before the 08:11:55 deadline; all claims checked)

The table is kept narrow, with three short columns, so it reads without horizontal scrolling.

| Claim    | Verdict      | Note                                          |
|----------|--------------|-----------------------------------------------|
| S9-EFORM | correct      | re-derived; 800 complex intrinsic models      |
| S9-TAIL  | correct      | re-derived; all identities to 1.3e-14         |
| S9-DET   | correct      | entries, det, Cauchy-Binet re-derived         |
| S9-CS10  | correct      | rank argument from 3.110(a)                   |
| S9-ROW   | correct      | from 3.91(a) + 3.110(a); general form tested  |
| S9-TYPES | correct      | thresholds exact (sympy)                      |
| S9-DEG3  | fixable gap  | bound u > 1/5 right; "0.2148" should be 0.2143|
| S9-LIGHT | correct      | 16/295 -> 4/31 exact                          |
| S9-SCORE | correct      | identities re-derived; (G4) tested            |
| S9-B4    | correct      | 16/5 < 53/16                                  |
| S9-34    | correct      | corollary of S9-B4; direct proof also checked |
| S9-HUB   | correct      | constants exact; final step = (9/2)(dB-dC)^2  |

Overall:
- No claim is wrong. The only correction is the parenthetical constant in S9-DEG3:
  u0 = (sqrt(33705) - 115)/320 = 0.21434.
- The attack's sub-case table is consistent with the verified claims:
  - EXCLUDED: all B-degrees <= 4 or all C-degrees <= 4, by S9-B4 and S9-34;
  - EXCLUDED: max u >= 63/64, by S9-HUB;
  - OPEN: everything else.
- Event-level conclusions have no direct numerical test, because no exact-trine realization exists. Their inputs
  (3.91(a), 3.110(a),(b), Lemma 1.1, 3.97(c),(d)) are verified statements. Their general (any realization) forms hold
  on all 21 test realizations.

Files (all in this folder):
- ref_models.py / .log: complex subspace models.
- ref_realizations.py / .log: general forms on rlz.py.
- ref_exact.py / .log: exact constants.
- ref_deg3_rand.py / .log: DEG3 threshold.
