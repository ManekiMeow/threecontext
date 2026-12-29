# Referee verdicts for d19c (round 8)

Start: 2026-12-25 12:52:08 UTC. Deadline: 13:52 UTC (60 minutes).

Verdicts are appended as reached.

Note: the session was paused from about 12:57 to 18:08 UTC. About 5 minutes of working time were used before the
pause, so the deadline (working time only) moves to 19:04 UTC.

Claims to check: D19C-ID, D19C-UNC-A, D19C-UNC-B (computer-assisted), D19C-NRCOVER, D19C-DEG1COVER, D19C-UNC-COUNT
(all marked proved), plus D19C-PM (dead end, model facts claimed proved) and D19C-SDP-SAT (numerical, checked for
reproducibility). There are no PRIOR- claims.

## D19C-UNC-B (computer-assisted): CORRECT  [18:13 UTC]
* Re-derived each of the 17 relations of the local model: <psi|x^> = |x^|^2 = c; <x^|x'^> = 0; <psi|Pi_V x^> = c (psi in
  S_V); idempotence and Hermiticity (G13 = G33, G15 = G23 = G35, G16 = G24 = G46, ...; real parts throughout);
  <Pi_Y x^|Pi_Z x^> = c Sum_{y,z} <g_x|g_y><g_y|g_z><g_z|g_x> = 0 because every nonzero term is a triangle. The real
  part of a PSD Hermitian Gram matrix is PSD, so complex realizations are covered. With <A_k, G> = 0 for the 17
  relations and <A_17, G> = G35, <S, G> = MU - c - c' + (12967/10000) G35, and <S, G> > 0 because S is positive definite
  and G is PSD with G00 = 1. Hence c + c' < 2163/10000 + 1.2967 s s' Re<g_x|Pi_Y|g_x'>, and u + u' > 533/10000 when
  Re<g_x|Pi_Y|g_x'> <= 0 (an uncovered pair has <g_x|Pi_Y|g_x'> = Sum_y <g_x|g_y><g_y|g_x'> = 0).
* Reran cert_unc.py: the exact LDL^T gives seven positive pivots, smallest 3.14e-4. Independent check ref_cert.py (log
  ref_cert.log): the relations are re-encoded from their meaning (the encoding equals the agent's CON); S is built in
  sympy Rationals; all seven leading principal minors are positive (exact), exact Cholesky succeeds, smallest eigenvalue
  1.5e-4. On 10368 (pair, Y) cases of the 21 rlz.py realizations (378 complex, including the zero-probability events
  that check_unc.py skips): relation residuals <= 7.1e-16, <S,G> equals MU - c - c' + 1.2967 G35 to 2.3e-15, and
  min <S,G> = 6.08e-3 > 0.
* The SDP optimum 0.216 (u + u' >= 0.056) is a numerical remark only; it is checked under D19C-SDP-SAT below.

## D19C-ID (proved): CORRECT  [18:13 UTC]
* Re-derived. (i) Pi_Y = (1 + S + D)/2, <g|g'> = 0, S psi = psi, D psi = 0, w perp psi give <g|S|g'> = <w|S|w'> + s s';
  Sw' = h' - w'/2 (Ew = Sw + w/2 for w in X' since Fw = w + (Pi_Y + Pi_Z)w, Pw = 0) and <w|w'> = -s s' give
  <g|S|g'> = <w|E|w'> + (3/2)s s'; <h|Dw'> + <Dw|h'> = <w|(SD + DS)|w'> + <w|D|w'> = <g|D|g'>. The second form uses
  <w|E|w'> = <h|w'> = <w|h'>. (ii) |Dw|^2 = <w|(1 - S^2)|w> = om^2 - |h - w/2|^2; w = 2h - 2Sw and (SD)^dag = DS = -SD give
  <w|D|w> = 2Re<h|Dw>; |(1/2 + D)w|^2 = om^2/4 + <w|D|w> + |Dw|^2 <= om^2/4 + 2 eta M + M^2 with M^2 = (3/4)om^2 + om eta -
  eta^2 >= |Dw|^2 (|e| <= om eta), which is A(u)^2 (eta^2 = u/4 by Lemma 1.1, om^2 = 1 - c = (8 + u)/9). Monotonicity:
  both radicands increase in om and in eta while eta < om/2, i.e. u < 1. (iii) real part plus Cauchy-Schwarz.
* ref_id.py (log ref_id.log), own code: 20736 ordered (pair, Y) cases of the 21 rlz.py realizations (complex, split and
  degenerate ones included): (i) in both forms to 1.3e-15; the (ii) identities to 4.5e-15; Lemma 1.1 to 5e-15;
  |(1/2 + D)w| - A(u) <= 2.2e-16; (iii) violation <= 5.1e-16. 40 synthetic subspace models (d = 19 and 20, real and
  complex, not realizations): (i) to 6.5e-16, (ii) to 1.9e-15, and the generic bound with eta = |Ew| holds.
* Minor wording: the summary calls |(1/2 + D)w| <= A(u) "sharp". Equality holds at u = 0. For 0 < u < 1 equality would
  need both e = om eta (w parallel to h) and h parallel to Dw, which together force <w|D|w> = 0 or eta = om/2, so the
  bound is not attained there. The claim itself does not use sharpness.

## D19C-PM (dead end; the model facts are claimed proved): CORRECT  [18:14 UTC]
* Re-derived by hand. In one plane p_th = (1 + R(2 th))/2, so p_alpha + p_beta + p_gamma - 3/2 = (1/2) Sum R(2 th_i), with
  eigenvalues +-(1/2)|1 + e^{2i th_gamma} + e^{2i th_alpha}|. With cos th_gamma = 1/3 and alpha = (1/sqrt3, -sqrt(2/3)):
  -1/9 - i 2sqrt2/9, modulus 1/3, so E = +-1/6 on W and E psi = 0. Lemma 1.1: |Eg|^2 = (1 - c)/36 equals (1 - 9c)/4
  exactly when c = 1/10. KF19 (Proposition 3.114(a)): |E psi_T|^2 = m(1 - m)/36, so the right side is
  (10 - t)/40 - t/360 = (9 - t)/36 for every T. The left side is (9 - t)/36 when the partner cosines are all 1/3
  (equality, context A) and (9 - t)(1/sqrt3 - 1/2)^2 < (9 - t)/36 otherwise. tr(A'B'C') = 9 (1/sqrt3)(1/3)(-1/sqrt3) = -1.
  The moment identity: (3/2)(1/2) + 0 = 3/4. Proposition 3.100(d) and Lemma 3.73(d) are identities that hold here (the
  first needs only the ranks; the second follows from Ew = (Y' + Z' - 1/2)w and Lemma 1.1). sigma = 0, 0.196, 0.196.
  E is invertible on W, so r_X = 9. The logic is sound: an inequality that follows from these ingredients holds in the
  model, and the model has r_X = 9 and no cosine 1/2.
* Reran pm_check.py; its output matches pm_check.log exactly. ref_pm.py (log ref_pm.log; own construction of the flat
  bases as (1 (+) R') DFT diag(phases)): E^2 = W/36 to 3.5e-17, Lemma 1.1 to 1.8e-16, KF19 for ALL T (|T| = 0..9, not
  only |T| <= 2) in all six orderings (24552 cases, min slack -2.5e-16), cosines 1/3 and 0.57735, rank 9 in every
  context.
* Wording: "KF19 ... (with equality)" holds only in the context whose partner pair has cosines 1/3 (context A). In
  B and C there is slack (9 - t)(1/36 - 0.00598). Harmless.

## D19C-UNC-A (proved): CORRECT  [18:17 UTC]
* Re-derived. If Re<g_x|Pi_Y|g_x'> <= 0, then D19C-ID(iii) gives (3/2)s s' <= eta A(u') + eta' A(u). Since u, u' <= u + u'
  <= T and A is increasing, this is <= ((sqrt u + sqrt u')/2) A(T) <= (sqrt(2T)/2) A(T). Also (3/2)s s' =
  (1/6)sqrt((1-u)(1-u')) >= (1/6)sqrt(1 - T). An uncovered pair has <g_x|Pi_Y|g_x'> = Sum_y <g_x|g_y><g_y|g_x'> = 0.
  Exchanging Y and Z gives the Z statement. Lemma 1.1 is the only input beyond D19C-ID.
* Constant: my own check uses only rationals, with square roots enclosed through integer isqrt (ref_consts.py,
  ref_consts.log). (sqrt(2T)/2 A(T))^2 <= 0.0262752 < 0.0265278 = (1-T)/36 at T = 9/200, a margin of 2.5e-4 in the
  squares. Reran unc_hand.py (mpmath iv, outward rounding); its output matches the log. The remark "exact threshold
  0.04842" is reproduced: the minimum over rays is on the diagonal, 0.04842.
* Consistency: 806 (pair, Y) cases of the realizations have u + u' <= 9/200 (all rigid pairs). There
  min Re<g|Pi_Y|g'> = 1/12 > 0 (ref_unc.py).

## D19C-NRCOVER (proved; extension computer-assisted): CORRECT  [18:17 UTC]
* Sum_A u = 10 - 9 = 1 (|A| = 10, Lemma 1.1), so Sum_{A-a} u = 9c_a. Each pair of A - a has u + u' <= 9c_a <= 9/200
  (u >= 0), so D19C-UNC-A gives a common neighbour in each other context. No positivity is needed: 9c_a < 1 forces c > 0
  on A - a. The covering count Sum_y C(n_y, 2) >= 36 and the bound 3|Y| >= 36 are elementary. The 10-event context of
  (10,10,10), (10,10,11) or (10,11,11) faces contexts with at most 11 events (33 < 36). Extension: an uncovered pair needs
  u + u' > 0.0533 (D19C-UNC-B), and u + u' <= 9c_a <= 0.0533 for c_a <= 533/90000. This even holds with equality
  allowed, so the strict "<" in the claim is fine.

## D19C-DEG1COVER (proved): CORRECT  [18:17 UTC]
* rho <= 0.045 and c_b <= 1/9 (Lemma 1.1) give c_a <= 1/200. Proposition 3.100(a) gives c_a > 1/326, hence
  c_b >= c_a/0.045 > 1/14.67 = 0.0682. Proposition 3.116(f) (= DEG1-NB) gives the thresholds n = 2: 0.2354, n = 3:
  0.0582, n = 5: 0.04505, n >= 6: 0.1138; with n >= 2 (3.116(f)) and rho <= 0.045 < 0.04505 this gives n_b = 4. Both
  cited results exist in exclusions/13 and say what is used. D19C-NRCOVER covers all 36 pairs in B and in C. N_B(a) = {b}
  gives N_A(y) - {a} = N_A(y) for y != b. b covers exactly the C(n_b - 1, 2) pairs of N_A(b) - {a} (a ~ b), so the
  nine events of B - b cover >= 36 - C(n_b - 1, 2) pairs (33 when n_b = 4, against 9*3 = 27), and 10*3 = 30 < 36 in C.
  The remark (column identity allows c_y up to 0.195) checks out: f = (4 - U)/9 gives
  c_y <= U(4 - U)/(1 - U)^2 = 0.195 at U = 0.045.
* Wording: the summary sentence "The nine events of B - b must then cover at least 33 pairs" holds only in the regime
  n_b = 4 (rho <= 0.045). Under c_a <= 1/200 alone the bound is 36 - C(n_b - 1, 2), which forces y != b only when
  n_b <= 5. The claim statement itself is precise.

## D19C-UNC-COUNT (proved; constants certified): CORRECT  [18:17 UTC]
* Re-derived. Each uncovered pair has sqrt u + sqrt u' >= kappa = sqrt(1-U)/(3A(U)), from D19C-ID(iii) with
  <g_x|Pi_Y|g_x'> = 0, A increasing, u, u' <= U and (1-u)(1-u') >= 1 - U. Summing gives e kappa <= Sum_x d_x sqrt(u_x)
  <= sqrt(Sum d_x^2) sqrt(U). Sum_x d_x^2 = Sum_{uncovered xy}(d_x + d_y) <= e(e+1) because d_x + d_y - 1 uncovered pairs
  meet {x, y}. Hence e kappa^2 <= (e+1)U. R_e decreases in U and increases in e, so U0 < R_e(U0) excludes every e' >= e for
  all U <= U0.
* Constants: ref_consts.py, exact rationals. U0 < R_e(U0) holds for (e, U0) = (1, 0.045), (2, 0.057), (3, 0.063),
  (4, 0.067), (5, 0.069), (6, 0.070), with margins 4.3e-4, 1.0e-3, 1.0e-3, 4.0e-4, 7.7e-4, 1.5e-3; these equal the
  agent's mpmath values. The thresholds 0.04537, 0.05787, 0.06384, 0.06733, 0.06963, 0.07126 and the limit 0.08077 are
  reproduced. The counting consequences (31 > 30; 31 - 3 = 28 > 27) are correct.
* Consistency: 180 (A, a, Y) cases from the 10-event contexts of the realizations show no violation (U is large
  there). Sum d^2 <= e(e+1) holds on 20000 random graphs, with equality for stars and triangles (ref_unc.py).
* Script nit, not an error in the claim: the docstring of unc_count.py and its first interval line say U0 = 47/1000 for
  e = 1, which is NOT certified (the printed check is False, since U*_1 = 0.04537). The claim uses 0.045, which is
  certified.

## D19C-SDP-SAT (numerical): REPRODUCED  [18:18 UTC]
* Reran sdp_unc.py, sdp_unc2.py and sdp_unc3.py; the outputs match the logs. sdp_unc2's log omits the lines that
  importing sdp_unc prints. ref_unc.py re-solves the 7-vector Y-uncovered SDP with CLARABEL and with SCS: both give
  0.2160000 at c = c' = 0.108; the primal is feasible to 1e-8.
* The extra relations of sdp_unc2.py (vectors Pi_Z Pi_Y x^ etc.) and sdp_unc3.py (P_{N_Y(x)} psi, disjoint
  neighbourhoods) were checked one by one: all are valid in every realization (idempotence/Hermiticity, psi-invariance,
  triangle-freeness, disjointness). So "the optimum does not move" is a statement about valid relaxations.
* Nit: "8/45 with R6-ORD" in the checks field should read 0.17766 (the SDP value). 8/45 = 0.17778 is the certified upper
  bound of R6-ORD, not the optimum.

Side check (not a claim): in the projection model sigma_BC = 0, the equality case of Proposition 3.100(d), and indeed
[E, A'] = 0 (1.5e-16) while [E, B'] != 0. This agrees with the agent's next-idea remark.

## SUMMARY  [18:19 UTC]
| claim | status claimed | verdict | notes |
|---|---|---|---|
| D19C-ID | proved | correct | every step re-derived; checked on 20736 realization cases and 23200 synthetic ones; "sharp" (summary only) holds only at u = 0 |
| D19C-UNC-A | proved | correct | constant re-certified with exact rationals (margin 2.5e-4 in squares); unc_hand.py reproduced |
| D19C-UNC-B | computer-assisted | correct | relations re-derived and re-encoded; exact sympy minors and Cholesky; <S,G> identity on 10368 realization cases |
| D19C-NRCOVER | proved | correct | elementary corollary; extension to c_a <= 533/90000 correct |
| D19C-DEG1COVER | proved | correct | 3.100(a), 3.116(f) cited correctly; the summary's "33 pairs" needs n_b = 4 (rho <= 0.045), as the claim says |
| D19C-UNC-COUNT | proved | correct | proof re-derived (Sum d^2 <= e(e+1)); all six certified thresholds re-checked in exact rationals; docstring nit (47/1000 not certified, not used) |
| D19C-PM | dead end (model facts proved) | correct | model re-derived by hand; KF19 checked for all T in all orderings; "(with equality)" only in context A |
| D19C-SDP-SAT | numerical | correct (reproduced) | 0.216 with CLARABEL and SCS; extra relations are valid; "8/45 with R6-ORD" should read 0.17766 |

No claim is wrong, and no fixable gap affects a mathematical statement. All programs were rerun and their logs
reproduced. Referee files in this folder: ref_consts.py/.log, ref_cert.py/.log, ref_id.py/.log, ref_pm.py/.log,
ref_unc.py/.log.
