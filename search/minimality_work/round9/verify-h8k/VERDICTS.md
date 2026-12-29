# Referee verdicts, round 9, direction h8k

Start: 2026-12-26 07:01 UTC. Deadline: 2026-12-26 08:01 UTC.

Verdicts are appended below as they are reached. The summary table is at the end.

## Verdicts (appended as reached)

Sources read: CONTEXT2-9, exclusions/13 (Lemma 3.68, Prop 3.86, 3.101, 3.102, 3.117-3.119 and the setting before
3.101), round8/h8close/NOTES.md (entries 1-22), round8/verify-h8close/VERDICTS.md, round9/h8k/NOTES.md, all h8k scripts.
Reproducibility: every h8k script was re-run (rerun_*.log here). check_colbex, check_cross_rlz, check_k1dreq,
check_k1ext and region_k2 reproduce their logs byte for byte. check_k1_rlz reproduces its log except that the stored
log lacks the first 6 "used:" lines; all numbers agree. Own exact algebra: ref_sym.py (sympy), log ref_sym.log, ALL OK.

- PRIOR-K2THETA: CORRECT (computer-assisted through K2-P2). I went through entries 12-22 of round8/h8close/NOTES.md
  and listed every place where COLB enters:
  K2-SUB (n_x - U_x <= 3 + 9 theta u_x/(1-u_x) on X_0, chord bound, needs theta < 158/399);
  K2-SUB+(iii) (n - U < 3 + 3 theta on X_0, n_x0 - 3 - U_x0 <= 3 theta at x0);
  entry 14 (sum over n_x = 4 of U_x >= m_4 - 3 theta, theta <= 1/4);
  K2-RESID(b) and entry 21 (U_x0 >= 1 - 3 theta);
  K2-TWIN-P1(b) (U_y* >= 1 - 3 theta);
  K2-P2(alpha) (U' <= 9 theta u*/(1-u*); Psi is linear in theta);
  K2-R (first form at x0: (1 - U)(1 + |f_x0|^2) <= 3 theta).
  Each of these is derived from c(n - 3 - U) + (1 - U)|phi|^2 = beta <= theta u, plus U <= 1 when the |phi|^2 term
  is dropped. No step uses the formula for theta* or uses chi in any other way. K2-X0COL, K2-DEG, K2-DREQ and
  K2-CLASSES do not use chi. Re-ran cert_p2b.py 1/6 256: OK, min gap 0.02647538. Re-ran the round-8 referee's exact
  ref_p2.py: same chain values, critical theta about 0.18038. Status: the case analysis is a hand proof, and the
  computer-assisted part is only K2-P2.
- COLB-EX: CORRECT. Re-derived the following.
  beta = sqrt(nu) chi Re(conj a b) + chi^2 |b|^2 = t^*Bt, and u = t^*Gt (3.86(a)).
  G > 0 iff 4 nu chi^2 < 1. Since 2 sqrt(nu) chi <= nu + chi^2 <= 1, G > 0 fails only at nu = chi^2 = 1/2.
  The extremes of the Rayleigh quotient are the roots of det(B - lG) = q(l).
  Closed-form roots, q(1/6) = (1 - chi^2(6 + nu))/36 and q(0) = -nu chi^2/4: all exact in ref_sym.py.
  The leading coefficient is > 0 and q(0) <= 0, so the roots straddle 0. Hence theta_ex < 1/6 iff q(1/6) > 0.
  Sharpness: B and G are real symmetric, so the extremal generalized eigenvectors are real. In 3.86 the tails are
  real up to one phase, so the constant is best possible even for real tails. The question whether such a t occurs
  as an actual event tail is not addressed, and the claim does not assert it.
  theta_ex <= theta*: theta* is valid for all t in C^2 (the COLB derivation is pointwise in t), so the supremum
  theta_ex is at most theta*.
  check_colbex.py re-run: identical log.
- K2-CLOSE-EX: CORRECT (computer-assisted only through K2-P2, inherited).
  If chi^2(6 + nu) < 1, then 4 nu chi^2 < 4nu/(6 + nu) <= 4/7 < 1, so COLB-EX applies with theta_ex < 1/6, and
  PRIOR-K2THETA applies.
  Threshold: chi^2(6 + nu) <= chi^2(7 - chi^2) because nu <= 1 - chi^2 (omega <= 1, 3.86(a)). Moreover
  chi^4 - 7 chi^2 + 1 > 0 iff chi^2 < (7 - 3 sqrt5)/2 = ((3 - sqrt5)/2)^2 (exact, ref_sym.py).
  The 3.101(g) form is a sufficient condition (the NOTES correction at 06:59 says so): chi_X^2 <=
  4 nu_X'(1 - nu_Y - nu_Z)/(1 - nu_X) and nu_X < 1 (3.118(e)).
  Consistent with the round-8 referee remark (theta_ex < 1/6 for chi <= 0.37, conservative).
- K2-OPEN-REGION: FIXABLE GAP (status only; the mathematics is correct). The first two facts are the contrapositive of
  K2-CLOSE-EX, which is computer-assisted (K2-P2). So K2-OPEN-REGION ("if H8 has k = 2 then ...") is computer-assisted
  by inheritance, not "proved". Corrected statement: unchanged, with status "computer-assisted (inherits the K2-P2
  certificate through K2-CLOSE-EX)". All steps re-derived:
  chi^2 >= 1/(6 + nu) > 1/7 (nu < 1, 3.118(e));
  chi >= (3 - sqrt5)/2 (contrapositive of the threshold);
  3.101(g) and (1 - nu_X - nu_X')/(1 - nu_X) <= 1 - nu_X' give 1/7 < 4 nu_X'(1 - nu_X');
  the roots of nu(1 - nu) = 1/28 are (1 -+ sqrt(6/7))/2 (exact, ref_sym.py);
  the product step needs 1 - nu_Y - nu_Z >= 0 (Theorem 3.76(b)(1)), which gives (1 - nu_Y)(1 - nu_Z) >= nu_Y nu_Z.
  Both factors are positive, so (1 - nu_Y - nu_Z)^2 > 1/784.
  Numerics: region_k2.py re-run identical (open fraction 0.7470). Own Monte Carlo ref_region.py (2e6 points):
  fraction 0.7463, min nu 0.04197 >= 0.03709, max nu 0.854 <= 0.9629, max nu_Y + nu_Z 0.95803 <= 27/28,
  min admissible chi 0.38199 >= 0.38197. The proved bounds are valid; they are not sharp (true min nu is about 0.042).
- COLB-EX+: CORRECT (one sentence of the proof needs a trivial fix). Re-derived the following.
  From 3.86(e): c delta = -Phi Psi and Psi^2 <= c(9 - n + U)(1 - U), so (1 - U)Phi^2 >= c delta^2/(9 - n + U).
  With the column identity: beta >= 6 c delta/(9 - n + U) (exact, ref_sym.py). Combine with beta <= theta_ex u.
  U = 1 forces Psi = 0 and delta = 0, so n = 4.
  (i): (n - 3 - U)/(9 - n + U) has U-derivative -6/(9 - n + U)^2 < 0, so its minimum over U <= 1 is (n - 4)/(10 - n).
  rho >= rho_n from 3.86(e) together with |phi|^2 <= u (3.101(a)).
  (iii): rho > 36(n - 4)/(10 - n) = 36/5, 18, 36, 72, 180 and u = rho/(9 + rho) = 4/9, 2/3, 4/5, 8/9, 20/21 (exact).
  The counting with sum_X u = 11 - 9 = 2 is right.
  Fix: "9 - n + U > 0 because n <= 9" fails for n = 9, U = 0. That case is impossible: Psi^2 <= 0 would force
  delta = 0, but delta = 6. Equally, nine rigid A-neighbours are impossible because k <= 2.
  check_colbex.py (C) re-run identical.
- CROSS: CORRECT. Re-derived the following.
  The second row of (C) (3.117(c)) is sum_a lam_a(3 s_a s_x + conj(lam_a) phi_x) = 3 s_x R_x + U_x phi_x, using
  |lam_a|^2 = u_a.
  COL-CS makes s R conj(phi) = -c delta/3 real.
  The cross formula is exact in ref_sym.py: with R a real multiple of phi, as forced by COL-CS.
  |t|^2 = u - cross by 3.86(a). The frame sum_X t t^* = I_2 is the lower 2x2 block of sum_x (s,a,b)(s,a,b)^* = I_3
  (3.86(a)), so sum cross = 0.
  lambda_max(G) = 1 + 2 sqrt(nu) chi <= 2.
  u-sums: N_X(a1) has 4 - 9/3 = 1 (k = 1); X_1, X_1 u X_2, X - X_0 have 3/4, 3/2, 7/4 (K2-CLASSES).
  So sum_S cross >= (sum_S u)/2 - 1, which gives -1/2, -5/8, -1/4, -1/8.
  Event level: check_cross_rlz.py re-run identical. In the rlz.py cases chi = 0, so cross = 0 there. Own test
  ref_cross_tw.py on 26 genuine twisted splits (round-6 builder, seed 21, 52 rank-one eight-plane pairs, chi^2 up to
  0.79): (C2) to 9.5e-15, COL-CS to 3.5e-16 and the formula to 3.1e-14 on 795 events. But cross_x is exactly 0 on
  every event there as well: a_x b_x = 0 in these realizations. So the formula with a non-zero value has no
  event-level test. It rests on exact algebra from two identities that are tested at event level.
- K1-SPLIT: CORRECT. Re-derived the following.
  (T2) divided by s_a s_a' with M_ax = s_a s_x conj(w_ax) gives
  sum over common neighbours of c_x conj(w_ax) w_a'x = 3/4 + (nu - 1/4) conj(r_a) r_a'.
  For a' = a1: r = 0 and w = 3, so the part on N(a) cap X_1 is 1/4. Here N(a1) = X_1, |X_1| = 4, mass 1/3
  (3.102(e)).
  Row sum: s_a = sum_x M_ax s_x gives 1, so the X_0 part is 3/4. Both are non-zero, so e_a, d_a >= 1.
  The mass and u-sums (X_0: 2/3 and 1; A_0: 1) are right.
  Own event-level test ref_cross_tw.py on genuine twisted splits with chi != 0: both parts on 3744
  (a, rigid a1) pairs, to 2.4e-15. check_k1_rlz.py re-run: same numbers.
- K1-DREQ: CORRECT. Re-derived the following.
  For d = 1 the complex single-term equation gives conj(r) f = 3/(4c) - 3 exactly. With c|f| = s|phi| <=
  sqrt(c(1 - 9c)) this gives rho >= 3(3/4 - p)^2/(p(1 - 3p)), p = 3c.
  For d = 2: |r| |sum c_i f_i| = 3/4 - 3m. Cauchy-Schwarz twice gives sum sqrt(c_i(1 - 9c_i)) <= sqrt(2m - 9m^2).
  The two square identities, (147/4)(p - 3/14)^2 and (25/16)(p - 3/5)^2, are exact in ref_sym.py, as are the
  extremal values at c = 1/14 and at c1 = c2 = 1/10, and u = 5/9, 1/17.
  Two d = 1 events would need u-sum >= 10/9 > 1.
  check_k1dreq.py re-run identical (minima 11.2509 and 0.5663).
- K1-TWIN: CORRECT. The single-term X_1 equation gives conj(r_a) f_x = 1/(4c_x) - 3 (real). f_x != 0 by H8-PHI0.
  c_x = 1/12 would give r_a = 0, a second rigid event. The rho bound (1 - 12c)^2/(16c(1 - 9c)) is exact in
  ref_sym.py. c_a = 1/(9 + rho_a) and y_a = s_a(3, r_a), so the twin class is determined by x.
  Own test: the general form on 2814 single-intersection cases of genuine twisted splits, to 4.3e-14.
- K1-COUNT: CORRECT. Double counting re-derived:
  sum_{A_0} e_a(1 - u_a) = sum_{X_1}(n_x - 1 - U_x) (u_a1 = 0) = 8 + sum_{X_1} delta_x, and
  sum_{A_0}(1 - u_a) = 8.
  For X_0, N_A(x) lies in A_0, so the sum is 21 + sum_{X_0} delta_x.
  Last claim: delta <= 0 when n <= 3. For n >= 4, U <= 1 and the column identity with COLB-EX give
  c delta <= theta_ex u.
- K1-EXTREME: CORRECT. Re-derived step by step.
  With e_a = 1 for all a, N_A(x) = {a1} u G_x for x in X_1, and the G_x partition A_0.
  M_ax = s_a s_x/(4c_x) by K1-TWIN, and y_a1 = (1, 0).
  (C) at x gives m(G_x) = 8c_x/3. This also forces G_x non-empty: G_x empty would give s_x = 3 s_x.
  It also gives sqrt(nu) a_x = (2/3) s_x r_x and rho'_x = 3g_x/(8c_x) - 9.
  phi_x = s_x kappa_x r_x/rho'_x, so cross_x = (2/3)(1 - g_x + 12c_x). This is exact in ref_sym.py, for any
  phase of r_x.
  Summing over X_1 gives -2/3. So sum_{X_1}|t|^2 = 5/3 and sum_{X_0}|t|^2 = 1/3, against
  sum_{X_0} u = 1 <= 2 sum_{X_0}|t|^2.
  "Equivalently" is right: 1 - u_a > 0 for every a, so sum_{X_1} delta = 0 iff all e_a = 1.
  check_k1ext.py re-run identical.
- NUM-THETA-REGION (numerical; reproducibility checked): theta_region.py re-run gives 2.2999679 at
  (0.345, 0.345, 0.6531) and max-min theta* 8.3778, with 0 monotonicity violations, as stated. Own Monte Carlo
  (ref_region.py, 2e6 points, chi^2 at its 3.101(g) maximum, which is <= 1 - nu automatically) gives 2.30044 at
  nu_Y = nu_Z = 0.3461, chi^2 = 0.6517. Monotonicity of theta_ex in chi^2: 0 violations in 2e5 samples.
  Reproduced ("about 2.30").
- Extra check (CROSS, event level): ref_cross_rlz_info.py is check_cross_rlz.py plus one diagnostic. It shows
  |cross_x| <= 3.9e-15 on all 387 rlz.py events, so there only the vanishing of the three-term formula is tested.
  Second seed of ref_cross_tw.py (seed 5; 29 twisted splits, 58 pairs, 875 events, chi^2 up to 0.60): (C2) 4.0e-15,
  COL-CS 3.5e-16, formula 1.1e-14, K1-SPLIT parts 3.6e-15 (4176 pairs), K1-TWIN 1.3e-13 (3246 cases).
  cross_x = 0 there as well.

## SUMMARY TABLE (written 07:11 UTC, before the 08:01 deadline)

One row per claim. Longer remarks are in the verdict entries above.

| claim            | attack status     | verdict      | main evidence (referee)                        |
|------------------|-------------------|--------------|------------------------------------------------|
| PRIOR-K2THETA    | computer-assisted | correct      | every COLB use is beta <= theta u; cert re-run |
| COLB-EX          | proved            | correct      | exact sympy: B, G, q(l), q(1/6), roots         |
| K2-CLOSE-EX      | computer-assisted | correct      | COLB-EX + PRIOR; chi_* = (3-sqrt5)/2 exact     |
| K2-OPEN-REGION   | proved            | fixable-gap  | math correct; status is computer-assisted      |
| COLB-EX+         | proved            | correct      | exact algebra; fix one sentence (n=9, U=0)     |
| CROSS            | proved            | correct      | exact algebra; (C2), COL-CS tested, chi != 0   |
| K1-SPLIT         | proved            | correct      | re-derived; own test on twisted splits         |
| K1-DREQ          | proved            | correct      | exact square identities, extremal cases        |
| K1-TWIN          | proved            | correct      | re-derived; own test, 6060 cases               |
| K1-COUNT         | proved            | correct      | double counting re-derived                     |
| K1-EXTREME       | proved            | correct      | exact: cross_x = (2/3)(1 - g + 12c), sum -2/3  |
| NUM-THETA-REGION | numerical         | reproduced   | 2.29997 (their grid), 2.30044 (own MC)         |

The fix for K2-OPEN-REGION: keep the statement and change its status to "computer-assisted (inherits the K2-P2
certificate through K2-CLOSE-EX)".

What is excluded and what is open after refereeing (H8, eight planes in (10,11,11)):

| case                                           | status    | basis                        |
|------------------------------------------------|-----------|------------------------------|
| k = 2, chi_X^2 (6 + nu_X) < 1 for X = Y or Z   | excluded  | K2-CLOSE-EX (via K2-P2)      |
| k = 2, otherwise                               | open      | K2-OPEN-REGION bounds, CROSS |
| k = 1, every a in A_0 has e_a = 1 (one X)      | excluded  | K1-EXTREME (any chi)         |
| k = 1, otherwise                               | open      | K1-SPLIT/DREQ/TWIN/COUNT     |
| k = 0                                          | open      | COLB-EX+, CROSS              |

Reproducibility: all seven h8k scripts re-run and reproduce their logs. The round-8 K2-P2 programs were re-run:
cert_p2b.py 1/6 256 OK (gap 0.0265); ref_p2.py finds 0 failing subintervals at 1/6.
Referee files (this folder): ref_sym.py/.log (exact algebra), ref_cross_tw.py/.log/_s5.log (event-level tests with
chi != 0 on genuine realizations), ref_region.py/.log (Monte Carlo region and theta check), ref_cross_rlz_info.py/.log,
rerun_*.log.

Finished 07:12 UTC (deadline 08:01). Returned the VERDICTS structure: 10 correct, 1 fixable-gap (K2-OPEN-REGION,
status label only), 0 wrong; NUM-THETA-REGION reproduced.
