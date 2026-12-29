# Round-9 briefing (read after CONTEXT2.md - CONTEXT8.md, which it extends)

In the repository now (exclusions/13-pair-reduction.md), Section 7 runs from 3.73 to 3.119. The round-7 results are
numbered statements; cite them by number, not by their round-7 ids:
* 3.105 (a) SEV3-CD, (b) SEV3-CDRATIO, (c) SEV3-ZB; Lemma 3.106 R56-BLOCK; Lemma 3.107 R56-NT;
  3.108 SEV3-COV (a)-(d), new part of SEV3-REMAIN (e), seven-plane SEV3-ZB (f); 3.109 SEV3-KORTH;
  3.110 SEV3-PRIV (a)-(e), exact-trine SEV3-ZB (f) (numerical remark after it: SEV3-H0, PRANGE, MT).
* Lemma 3.111 R56-TAIL3LE (computer-assisted, threshold 0.535); 3.112 R56-STR (a)-(e), R56-RED (f), R56-LOSS (g),
  R56-DUAL (h); Theorem 3.113 R56-SMALL (computer-assisted).
* 3.114 KF19; 3.115 DEG1-LINE (a)-(c), (e); 3.116 DEG1-KF, DEG1-LINE(d), DEG1-COL, DEG1-NB.
* 3.117 E8-SIGN; 3.118 E8-ISO (a), E8-SPERNER (b), E8-DEG (c), E8-IRR new part (d), E8-NU (e); 3.119 E8-FK (a), (b),
  E8-MATCH (c), E8-YZRANK (d).
* Notation changed when written up: round-7 pairs (W, X) became (X, Y); D_WX -> vartheta_XY (tail number); c(S) -> m(S);
  D(a) -> N_D(a); Cov(a) -> Cov_Y(a); kappa_X(W) -> gamma_Y(X); the Gram block O -> Y_XY; V of SEV3-ZB -> M;
  h_1, h_2 -> h_8, h_9; Y^A_B -> Theta_AB; D_AB -> tr|Theta_AB|; X = (sqrt3/4)Gamma written out; A*, B* -> A_R, B_R;
  R1, B1, C1 -> R_1, B_1, C_1; Lambda_r(YZ) -> beta_r(Y, Z); rho = c_a/c_b -> q; K -> K_ab; N = G - 2K -> calS;
  xt_x -> x~_x; G_YZ -> Y_YZ; Xi_S -> calG_S. SEV3-DD is not written up (trivial).
* Next free statement number: 3.120.

Round-8 claims with proofs: round8/round8_results.json (keys "attack:<key>", "verify:<key>"), running logs
round8/<key>/NOTES.md, referee reports round8/verify-<key>/VERDICTS.md (keys h8close, r1seven, r2gap, d19c). Every
claim below was re-derived by an independent referee; verdict correct unless a fix is noted. They are NOT yet in
exclusions/13.

## h8close (eight planes in (10,11,11), H8; all 17 claims correct)
Notation as round7/eight3: y_a = (3s_a, lam_a), r_a = lam_a/s_a, rho_a = |r_a|^2 = 9u_a/(1 - u_a); phi_x = sqrt(nu)a_x +
chi b_x, f_x = phi_x/s_x; n_x = |N_A(x)|, U_x = sum of u_a over N_A(x); theta*_X = chi(sqrt(nu)/2 + chi)/(1 + 2sqrt(nu)chi)
for chi_X <= 1/2 and 1/4 + (chi^2 - 1/4)/(1 - 2sqrt(nu)chi) for chi_X > 1/2. k = number of rigid events of A (k <= 2).
* Any k: H8-PHI0 (phi_x != 0 for all x in Y u Z); H8-DEG2 (|N_X(a)| = 2 => u_a >= 1/(1 + 3nu(2 - nu)) > 1/4);
  COLB (chi conj(phi_x) b_x <= theta*_X u_x, so n_x <= 3 + U_x + 9theta*_X u_x/(1 - u_x)); COL-CS (R_x conj f_x =
  (3 - n_x + U_x)/3 with R_x = sum s_a lam_a over N_A(x); for n_x = 3, U_x <= 27u_x/(1 + 8u_x)); YZ-CALC (the (Y, Z)
  analogues of (R), (T2), (3P), (SA), the sign matrix, with the tail matrix C = [[0, tau_Z], [tau_Y, rho]]);
  TAIL-COVER (Y-pairs without common Z-neighbour have |t_y||t_y'| >= s_y s_y'; nested neighbourhoods give 3s_y s_y').
* k = 2: K2-CLASSES (N_X(a1) cap N_X(a2) = {x0}, c_x0 = 1/12; classes X_1, X_2 of 3 events with mass 1/4; X_0 of 4
  events with mass 5/12, each c in (1/12, 1/9)); K2-DEG, K2-DREQ (u-bounds by X_0-degree d_a); K2-SUB, K2-SUB+/K2-M4;
  K2-X0COL; K2-TWIN-P1 (heavy events at a common X_0-neighbour are twins); K2-P2 (computer-assisted, exact rationals;
  breaks down near theta* = 0.1804); K2-R; K2-RED (reformulation only).
* THEOREM K2-CLOSE+ (computer-assisted through K2-P2 only): k = 2 is impossible if theta*_X < 1/6 for X = Y or Z, in
  particular if chi_Y < 1/3 or chi_Z < 1/3. The referee notes: COLB with the sharp constant would reach chi <= 0.37.
* Remaining: k = 2 with theta*_Y, theta*_Z >= 1/6 (sub-cases in the h8close table: 1/6 <= theta* < 1/3 with at least
  two events of A_0 with u_a > 25/133; theta*_Y, theta*_Z >= 1/3); k = 1; k = 0.

## r2gap (rank two, n_t = 7 - m in {5, 6}, all cross-degrees <= 3; correct except as noted)
* R2G-AB: exact trace norm of the AB coupling block, tr|[[0, X], [X^*, 4X^*X]]| = 2 sum sigma_i sqrt(1 + 4sigma_i^2);
  loss sqrt((3/4)eps(m + 3eps/4)).
* R2G-TAILBC (computer-assisted, ref_bb_iv.cpp unchanged, separate thresholds): D_AB >= tau1, D_AC >= tau1, D_BC >= 7/12
  cannot all hold for tau1 in {0.53, 0.525, 0.52, 0.515, 0.5125} (hardest type 4.8M-74.9M boxes).
* R2G-SMALL2 (computer-assisted): eps <= 0.006656 (m = 1), eps <= 0.00334 (m = 2) forces a cross-degree >= 4.
* R2G-TOP-INEQ: eps(1 - y^2) <= 1/4 - q^2 (improves 3.96(f)); R2G-TOP (computer-assisted, exact rational re-run by the
  referee): D_BC > 7/12 => eps < 0.1479; fix: the "in particular" clause needs a positive realization of an open
  partition (as in R2G-WINDOW).
* THEOREM R2G-WINDOW (computer-assisted): under degrees <= 3 the window is 0.006656 < eps < 0.1479 (m = 1) and
  0.00334 < eps < 0.1479 (m = 2) (was 0.0028457 / 0.0014863 < eps < 0.18484, Theorem 3.113).
* RG-SYM (B and C enter the LL-blocks symmetrically), RG-LIN (Theta_BA linear in P_L, block form, tr|Theta_BA| = D_AB),
  RG-RELAX (one problem for all eps >= 0; eps = 0 is the n_t = 7 tail), RG-OMEGA (eliminates the free eigenvalue of W_LL
  in 3.112(h) for m = 1).
* Numerical (R2G-NUM, reproduced): relaxed max-min 0.5236-0.5269 at eps = 0, decreasing in eps; with D_BC >= 7/12
  imposed, max min(D_AB, D_AC) about 0.492 for every eps. Conjecture RK2-56DEG-CLOSE (the window is empty).

## r1seven (rank one with seven planes in (10,10,x); correct except as noted)
* R1-DEG4/4', R1-DEG1 (any number of planes): the GF identity of a non-A event w has defect delta_w = lam_w - phi_w
  = -2<Pi_Z l|g_w>, sum over w in Y of |delta_w|^2 = ||2Pi_Y Pi_Z l||^2 (= Delta_AY with seven planes); n_w >= 4 costs
  >= 4c_w(n_w - 3 - U_w)(1 - U_w); one A-neighbour costs exactly 36c_w c_a/u_a; 2 or 3 A-neighbours cost nothing.
* R1-TAIL (a)-(c) proved: vartheta_AB, vartheta_AC < 3/4; min(vartheta_AB, vartheta_AC) <= sqrt5/4;
  min(vartheta_AB, vartheta_BC) < 2/5. (d)-(f) computer-assisted (exact rational branch and bound): min(vartheta_AB,
  vartheta_BC) < 0.371, and < 0.37099 (referee, both programs); nu_BC >= 0.777 => vartheta_AB < 1/3; x = 10: sum of the
  three < 1.26 (deficiencies sum > 1.32).
* R1-DD (at most 8 pairs of A uncovered in both B and C), R1-AROW (A-row identities split by context).
* R1-TRINE (x = 10, nu_BC = 1/4): a <= 1/4, Delta_BC in [9a^2 - 3a/2, 3a/4] (so <= 3/16), every pair of B and of C
  covered by the other context; under the {3,4} pattern exactly six C-events have 4 B-neighbours and a > 4/27. FIX: only
  "at least ONE C-event and one B-event have >= 4 neighbours in the other context" follows (not three).
* R1-CONS: no sparse pair; degree >= 4 events in (B, C) and in (A, B) or (A, C); def > 0.5053 with a D-independent set
  I, |I| >= |N_D(I)| + 4; FIX: delta(N_D(I)) > 0.0609 needs the 0.37099 certificate (else 0.0608).
* R1-TAIL-NUM corrected: sup min(vartheta_AB, vartheta_BC) in (0.37090, 0.37099); for x in {11, 12} the sum of the three
  tail numbers has sup 7/4 (not 1.48).
* Open: everything; the "escape" configurations have U_y close to 1 (A's u-mass concentrated) or small-probability
  events carrying the high degrees.

## d19c (dimension 19 and general covering; all correct)
* D19C-ID (any realization): 2<g_x|Pi_Y|g_x'> - (3/2)s s' = <h|(1/2 + D)w'> + <(1/2 + D)w|h'>, D = Pi_Y - Pi_Z,
  |(1/2 + D)w| <= A(u); Re<g_x|Pi_Y|g_x'> >= (3/4)s s' - (1/4)(sqrt(u)A(u') + sqrt(u')A(u)), equality for rigid pairs.
* D19C-UNC-A (any realization): u_x + u_x' <= 9/200 => x, x' have a common neighbour in each other context.
* D19C-UNC-B (computer-assisted, exact rational certificate, any sizes): c_x + c_x' < 0.2163 + 1.2967 s s' Re<g_x|Pi_Y|
  g_x'>; so a Y-uncovered pair has u_x + u_x' > 0.0533.
* D19C-NRCOVER: a 10-event context with c_a <= 1/200 (with UNC-B: c_a < 0.00592) has every pair of A - a covered in
  each other context, sum_y C(n_y, 2) >= 36; in (10,10,10), (10,10,11) and the 10-event context of (10,11,11) some y
  has >= 4 neighbours in A - a.
* D19C-UNC-COUNT: e uncovered pairs force 9c_a >= (e/(e+1))(1 - 9c_a)/(9A(9c_a)^2); c_a <= 7/900 gives e <= 5.
* D19C-DEG1COVER (d = 19, N_B(a) = {b}, c_a <= 1/200, which contains rho <= 0.045): all 36 pairs of A - a covered in B
  and C; some y in B - b and some z in C have >= 4 neighbours in A - a.
* Dead end D19C-PM: KF19 sums, Lemma 3.73(d), 3.100(d), sigma >= 0 cannot bound r_X (projection model with cosines 1/3,
  1/sqrt3 and r_X = 9 satisfies all). D19C-SDP-SAT: local Gram SDPs saturate at c + c' = 0.216; better thresholds need
  non-local input.

## Dead ends found in round 8 (do not repeat)
* H8: none reported beyond the method limits (K2-P2 chain stops near theta* = 0.1804).
* Rank two: tau1 = 0.51 in R2G-TAILBC did not finish in time (box counts grow about 2.5x per 0.0025 step).
* Seven planes, rank one: the tail route stops at 0.3707 (true supremum of min(vartheta_AB, vartheta_BC) about 0.37091).
* d = 19: aggregated SDPs in KF19-type quantities (D19C-PM); richer local SDPs (0.216); a first-order mass count for
  degree one; refining Theorem 3.94 at c = 1/200.

## Open after round 8
* Eight planes (H8): k = 2 with theta*_Y, theta*_Z >= 1/6; k = 1; k = 0.
* Seven planes in (10,10,x): r = 1 open (R1 table), r = 2 needs degree >= 4 (Theorem 3.99) but is not excluded.
* r = 2 with n_t in {5, 6}: window 0.006656 (0.00334) < eps < 0.1479 under degrees <= 3; nothing without that.
* r >= 3: open; tail method needs Proposition 3.90(a) above 0.661.
* d = 19: degree one (|N_A(b)| = 4 with rho <= 0.045; c_a in (1/200, 1/25]); the general case (r_X >= 3).
* Every "degree >= 4 forced" result still needs a matching exclusion of the degree >= 4 configurations.

## Caching and time rules (as before, with round9)
* Working folder: /home/user/threecontext/search/minimality_work/round9/<your-key>/. Never run git; the main
  session commits the folder.
* Running log NOTES.md (VERDICTS.md for referees): append after every significant step, at least every 15-20
  minutes. If it already exists when you start, read it and continue from it.
* Small scripts, OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1, foreground commands under 2 minutes; split longer
  computations into independent parts.
* Your deadline counts from when you start. Run `date -u` first; write the start time and deadline at the top of
  your log. Use the time: if the target is not reached, keep working on the next most promising idea until the
  deadline; then write the final report into the log and return it.
* Sessions can be paused externally (usage limits). If you notice a long gap, count only working time.
