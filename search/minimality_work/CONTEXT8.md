# Round-8 briefing (read after CONTEXT2.md - CONTEXT7.md, which it extends)

In the repository now (exclusions/13-pair-reduction.md), Section 7 "Sub-cases of the nine-block regime" runs from
3.73 to 3.104. The round-6 results are now numbered statements; cite them by number, not by their round-6 ids:
* 3.89 (a) RK2-HALF, (b) RK2-DUAL; 3.90 (a) RK2-DEG+, (b) RK2-D5; 3.91 S2-BUDGET (a)-(f), S2-DEG34 (g);
  3.92 R6-ORDFORM (a), R6-ORD (b), R6-GOOD8 (c)-(e); 3.93 R6-FAR (a), (b) (fixed), R6-PINT (c), (d); 3.94 R6-MIN.
* 3.95 RK2-ID (a)-(f), RK2-RED (g); 3.96 RK2-POLAR (a)-(c), RK2-56 (d)-(g); 3.97 S2-SHAPE (a)-(d), S2-ZDISC (e),
  S2-SPARSE (f), S2-DEG-C (g), (h); Lemma 3.98 RK2-TAIL3 (a; thresholds 7/12, 0.55, 0.54 proved in interval
  arithmetic), RK2-TAIL2 (b), RK2-TAILSUM (c); Theorem 3.99 RK2-DEG3 (a), RK2-D5C (b), RK2-DEF (c).
* 3.100 dimension 19 (R6-MIN consequence, R6-Z9, R6-SIG).
* 3.101 C8-TWO, C8-S, C8-RPM, C8-UNC, C8-NEG, C8-BUDGET, C8-TS, C8-KAPPA (corrected); 3.102 C8-RAYS, C8-WIDE,
  C8-COVER, C8-RIGID; Theorem 3.103 C8-FIFTY; 3.104 C8-PMSUM, C8-THREE (conditional).
* Notation changed when written up: Theta_XY = Pi_X Pi_Y Pi_X - Pi_X/4 - (3/4)P (was Y_X); Delta_Y(g) (was D_x);
  Delta_XY (was P_XY); m_XY (was M_XY); Lambda_X (was M_X); T_L, G_L; Upsilon (the operator kappa of RK2-56);
  calZ_B (the graph Z of S2-ZDISC); vartheta (tail numbers D); Xi (the matrix Z of R6-Z9); chi_X (the scalar kappa_X
  of the eight-plane case); varkappa(r) (was chi(r)); eta = 1/4 - nu; K_X.
* Next free statement number: 3.105.

Round-7 claims with proofs: round7/round7_results.json (keys "attack:<key>"), running logs round7/<key>/NOTES.md,
referee reports round7/verify-<key>/VERDICTS.md (keys seven3, rank56, eight3, d19b). Every claim below marked
verified was re-derived by an independent referee; no fixes were needed. They are NOT yet in exclusions/13.

## seven3 (seven common trine planes in (10,10,x); verified)
* SEV3-CD (any realization, contexts W != X, all c > 0 on W): tr|Theta_WX| >= (3/4) s^T V s / ||P_s V P_s|| for
  every real symmetric V supported on the edges of D_X (P_s = 1 - s s^T); uses Theta s = 0. Sharper than 3.89(b)
  for dense D; equality on H33-type pairs.
* SEV3-CDRATIO: tr|Theta_WX| >= (3/4) sum_a c_a c(D(a)) / max_a [c_a + c(Cov(a))], Cov(a) = W - D(a) - {a}.
* SEV3-COV (seven planes, |W| = 10): vartheta_WX > (3/4)(8/9 - kappa)/(1/9 + kappa), kappa = max_a c(Cov_X(a));
  so some event of W shares X-neighbours with >= 3 others; if all |Cov(a)| <= 3 then vartheta_WX > 15/16; at most
  one of the three pairs is that sparse.
* SEV3-KORTH (W a 10-event context with seven common trine planes, X another context; W_R = S_W cap R, zeta_a =
  P_{W_R} g_a, H = P_{W_R} Pi_X P_{W_R} - P_{W_R}/4, rho_hat_a = (1, zeta_a/s_a), phi_hat_x = (3s_x, 2P_{W_R} E g_x)
  in C^3, H' = (3/4) + H): rho_hat_a^* (sum_{x in N_X(a) cap N_X(b)} phi_hat_x phi_hat_x^* - H') rho_hat_b
  = delta_ab/(4c_a). So D-edges are H'-orthogonal, a pair covered exactly by C is K_C-orthogonal, and if all pairs
  of N_W(x) are covered only by x, at most 3 of its points are K_x-non-isotropic.
* SEV3-PRIV (exact-trine pair of 10-event contexts, nine cosines 1/2): U = 2O - s_W s_X^T is unitary,
  U_ax = -s_a s_x on non-edges; D-graphs empty (every two events share a neighbour); no x with |N_W(x)| >= 3 is the
  only common neighbour of every pair in N_W(x); at least |N_W(x)| events x' != x of X have a neighbour in N_W(x);
  some pair has >= 2 common neighbours.
* SEV3-ZB (any positive realization): for z in the third context with N_X(z) non-empty, P = N_W(z), Q = N_X(z),
  y = s_Q/|s_Q| (supported on Q), V = 2O - 2 s_W s_X^T (O the W x X Gram block): V^*V = I - s_X s_X^T + 4 Theta_XW
  and 4c(P)c(Q) + c(Q) = 1 + 4 y^* Theta_XW y - |(Vy) restricted to W - P|^2 <= 1 + 4 y^* Theta_XW y (also with W, X
  exchanged). With seven planes and |X| = 10 the right side is <= 1 + 4 max(h_1, h_2, 0); for an exact-trine pair
  4c(P)c(Q) + max(c(P), c(Q)) <= 1.
* SEV3-REMAIN: a seven-plane counterexample has a pair (W, X), |W| = 10, with vartheta_WX < 0.54, def > 0.28 (both
  directions if |X| = 10), every CD bound < 0.54, kappa_X(W) > 0.4702 (some event of W shares X-neighbours with
  >= 5 others) and the covering constraints of SEV3-COV. (Partly overlaps Theorem 3.99(c).)
* SEV3-DD trivial. Numerical: SEV3-H0 (exact tails exist with vartheta_AB = 0, both D-graphs of (A,B) empty, and
  vartheta_AC = vartheta_BC = 0.5728 > 0.54: D-edge bounds plus tail lemmas cannot close seven planes; event-level
  identities are needed), SEV3-PRANGE, SEV3-MT (dead ends). Conjecture SEV3-CLOSE.

## rank56 (rank two with n_t = 7 - m, m in {1, 2}; verified)
* R56-TAIL3LE (computer-assisted, interval arithmetic, round6/verify-rank2/ref_bb_iv.cpp): Lemma 3.98(a) holds with
  the constraint relaxed to Re tr(P_A P_B Q) <= -1/8 and Q any contraction 0 <= Q <= 1; threshold 0.535 proved.
* R56-STR: exact tail structure: tilt map Gamma: L -> C^m with Gamma^*Gamma + J^*J = 1; eps = tr Gamma^*Gamma
  = (16/3)||Upsilon||_HS^2 = sum_u ||Pi_A phat_u||^2; tr(P_L P_B1 P_C1) = -1/8 - 3eps/8;
  Theta^A_B = [[0, X], [X^*, 4X^*X + H_B]], Theta^A_C = [[0, -X], [-X^*, H_C]], X = (sqrt3/4)Gamma; Theta^B_C reduces
  to P_B1 P_C1 P_B1 - 1/4.
* R56-RED, R56-LOSS: (L, B1, Pi_C) satisfies the hypotheses of R56-TAIL3LE; vartheta_BC is exact; the AB and AC
  numbers lose at most 2||X||_1 (plus 3eps/4 for AB), ||X||_1 <= (sqrt3/4) sqrt(m eps).
* R56-SMALL (computer-assisted): (10,10,x), x <= 12, a 10-event context with r = 2, n_t in {5, 6}: if
  (sqrt3/2) sqrt(m eps) + (3/4)eps <= 7/12 - 0.535, some cross-degree is >= 4 (eps <= 0.0028457 for m = 1,
  eps <= 0.0014863 for m = 2). With 3.96(g) (eps < 0.186 if all B-C degrees <= 3) the open window under degrees
  <= 3 is 0.0028 < eps < 0.185 (m = 1) and 0.0015 < eps < 0.185 (m = 2).
* R56-BLOCK (trace-norm bound for tilted blocks; the sqrt(eps) loss is first order only at near-half cosines),
  R56-DUAL (exact Lagrangian bound for the tilted tail), R56-NT (n_t is the same for all contexts; table of
  (r_A, r_B, n_t): n_t = 7 -> r in {1,2}; 6 -> {2,3}; 5 -> {2,3,4}; <= 4 -> r >= 3).
* Numerical: relaxed tail max-min 0.5236 (|C| = 10) / 0.5269 (|C| = 11, 12) at eps = 0, decreasing in eps
  (conjecture R56-MONO); R3-NUM: rank three with six planes has tail max-min 0.6607 > 7/12, so Proposition 3.90(a)
  at 7/12 cannot exclude r = 3 by tails; the referee's event-level numerics give min tr|Theta| about 0.77-0.83
  under degrees <= 3.

## eight3 (eight planes in (10,11,11); verified)
* E8-SIGN: N = G - 2K is a partial isometry up to rank one, N N^* = I - (1 - omega) conj(lam) lam^T; identities
  (3P), (SA), (T2), (O), (R), (C). E8-MIN: all of these follow from (R), (T2) and the frames (no new information);
  the global column sum is a tautology given (R). PRIOR-R = Proposition 3.86(d)/3.75(a) in scalar form;
  PRIOR-C8F = 3.101(a) first part (and the pair system implies the u-formula of 3.86(a)).
* E8-SPERNER: for X in {Y, Z} the ten sets N_X(a) form an antichain, each of size >= 2. E8-ISO: an isolated edge
  would force g_a parallel to g_x.
* E8-DEG: m_N - 1/3 = (Q_N - nu) u_a/(9c_a) for N = N_X(a); |N_X(a)| = 2 => u_a >= 1/4 (at most 3 such events in A
  over Y and Z together); a rigid a has |N_X(a)| >= 4; |N_X(a)| = 3 => Q_N < nu;
  sum_a (|N_Y(a)| + |N_Z(a)|) >= 54.
* E8-FK: G_YZ is invertible; Frobenius-Koenig gives |N_Y(a)| + |N_Z(a)| <= 11, an intersection/union version and a
  Hall surplus for G_AX. E8-MATCH: a perfect matching y -> pi(y) of Y-Z edges with disjoint A-neighbourhoods
  (n_y + n_pi(y) <= 10). E8-YZRANK: G_YZ + 2K^YZ has rank <= 3.
* E8-IRR: for n_x >= 4, 4c_x(n_x - 3 - U_x)(1 - U_x) <= chi^2 |b_x|^2 (compare 3.101(e)). E8-NU:
  nu_X < (1 + sqrt 0.98)/2 = 0.994975.
* Numerical: E8-NM, E8-FROZEN, E8-RMAP (pair-probe near-misses sit at nu = 1 and are not near exact solutions).
  Conjecture C8-PAIR still open.

## d19b (dimension 19; verified)
* KF19 (d = 19, every event x of every context X, no degree hypothesis): with k_j the cosines of (Y', Z'), the
  eight smallest (k_j - 1/2)^2 sum to at most 2c_x/(1 - c_x); subset version for T in X:
  Lambda_{9-t} <= (1/4) sum_{X - T} u - |E psi_T|^2/(1 - m(T)); an exact block identity.
* DEG1-KF (N_B(a) = {b}): eight of the nine (B, C) cosines have sum (k_j - 1/2)^2 <= 1/12; every other event of A
  has c_x >= 1/9 - c_a.
* DEG1-LINE: E g_x = -(s_a s_x/(1 - c_a)) E g_a + E v_x with sum |E v_x|^2 = 2c_a/(1 - c_a); the coupling
  T_ax = 2 s_a s_x/(1 - c_a) + <E g_a|E v_x>; a is joined by 3-paths with Re T_ax > 0 to >= 8 of the 9 other events
  of A. In d = 19 generally: u_a <= 4/163 => Re T_ax > 0 for all nine partners.
* PRIOR-COLID (any realization): s_y(1 - 3 f_X(y)) = 2 <g_y|E psi_{N_X(y)}> (real).
* DEG1-COL: exact identity at b with a bound. DEG1-NB: with rho = c_a/c_b, |N_A(b)| = 2, 3, 5, >= 6 force
  rho > 0.2354, 0.0582, 0.0450, 0.1138; so c_a <= 0.045 c_b forces |N_A(b)| = 4; |N_A(b)| = 2 also forces
  c_b < 0.0978.

## Dead ends found in round 7 (do not repeat)
* Seven planes: D-edge bounds (3.89(b), CD, CDRATIO, 3.96 with phi = 0) plus Lemma 3.98 alone (SEV3-H0); budget plus
  covering for D-empty pairs; near-trine pair forcing small tails (m(t) >= 0.616); PRIV under perturbation (not
  stable); private triangles; cross-pair zero blocks with typical tail values; doubly uncovered pairs.
* Rank two: uniform perturbation from the n_t = 7 tail (loss O(sqrt eps), gain O(eps); capped near eps = 0.0045
  even with sharper certificates); the sum form of the tail lemma; reordering the triple; replacing B1 by
  ran(Pi_B P_L); relaxing Q on all of R; O(eps) slack identities (only eps ~ 0.185); tails alone for r = 3.
* Eight planes: (3P), (SA), (O), N N^* beyond (R) + (T2); Frobenius-Koenig and matching counts against >= 54;
  X-side Sperner (one complex equation); robust Lemma 3.68 without an explicit stability constant; the pair-probe
  residual as a proxy; counting equations against unknowns.
* Dimension 19: refining R6-MIN (3.94) for the degree-one window; local identities at a and b (all reduce to known
  ones); perturbative use of the eight-plane shape; the chain degree one => near-trine planes => small c_b;
  covering counts with Frobenius error bounds; aggregated PINT (5% gap); the trine-plane symmetry (already used).

## Open after round 7
* Seven planes in (10,10,x) (r = 1, or r = 2 with n_t = 7): reduced to SEV3-REMAIN; needs event-level arguments.
* r = 2 with n_t in {5, 6}: under all cross-degrees <= 3 only the eps-window above; without degree hypothesis open.
* r >= 3: open (the bulk); tail method blocked unless 3.90(a) is raised above 0.661.
* Eight planes in (10,11,11): C8-PAIR open.
* d = 19: degree one open for |N_A(b)| = 4 with rho <= 0.045 and for rho > 0.045; contexts with r_X >= 3 open.
* Aligned pairs (as before); Conjecture 3.58.

## Caching and time rules (as before, with round8)
* Working folder: /home/user/threecontext/search/minimality_work/round8/<your-key>/. Never run git; the main
  session commits the folder.
* Running log NOTES.md (VERDICTS.md for referees): append after every significant step, at least every 15-20
  minutes. If it already exists when you start, read it and continue from it.
* Small scripts, OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1, foreground commands under 2 minutes; split longer
  computations into independent parts.
* Your deadline counts from when you start. Run `date -u` first; write the start time and deadline at the top of
  your log. Use the time: if the target is not reached, keep working on the next most promising idea until the
  deadline; then write the final report into the log and return it.
* Sessions can be paused externally (usage limits). If you notice a long gap, count only working time.
