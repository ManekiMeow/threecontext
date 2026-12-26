# round9 / h8k : finish eight common trine planes in (10,11,11)

START: Fri Dec 25 19:34:23 UTC 2026
DEADLINE: Fri Dec 25 21:14:23 UTC 2026 (100 minutes working time)

## Log

- 19:34 started; reading CONTEXT2..9, exclusions/13 Sections, round8 h8close.
- 19:42-19:52 reading done (CONTEXT2-9, exclusions/13 3.73-3.76, 3.86, 3.101-3.104, 3.117-3.119, 01 Thm 3.1, 03 Cor 3.2,
  round8 h8close NOTES + VERDICTS). Exploration (no claims yet):
  * theta_region.py: max over the allowed (nu_Y, nu_Z, chi_Y, chi_Z) (3.101(g), nu_Y + nu_Z <= 1) of
    min(theta_ex,Y, theta_ex,Z) is about 2.30 (at nu_Y = nu_Z = 0.345, chi^2 = 0.653); so "both theta large" is NOT
    excluded by the tail geometry: per-event column bounds (COLB/theta_ex) cannot close k = 2 alone.
  * S18-type deficiency vectors d_a = z - n_a (Bloch) for the H8 frame y_a in C^2: Sum_{a<b} d_a.d_b = 0 and for every
    x: P(N_A(x)) := Sum_{a<b in N_A(x)} d_a.d_b = 18|R_x|^2 - 2U_x(1 - U_x) = 2 delta_x^2/|f_x|^2 - 2U_x(1-U_x),
    delta_x = n_x - 3 - U_x (the last form uses COL-CS). In S18 (chi = 0) P = 0 on 3-sets; in H8 the n_x >= 4 events
    are needed for covering and the identity is only the pair count plus corrections: no contradiction (DEAD END for a
    direct S18 transfer; the identity itself is trivial given COL-CS).
  * Perturbative (nearly rigid) counting again needs u ~ 1e-3 (confirms round-8 dead end).
- 19:52-20:10 (derived by hand, not yet logged before the pause; checks pending):
  * COLB-EX: beta_x = chi Re(conj(phi_x) b_x) = t*Bt, B = [[0, chi sqrt(nu)/2],[chi sqrt(nu)/2, chi^2]], u_x = t*Gt,
    G = [[1, 2 sqrt(nu) chi],[2 sqrt(nu) chi, 1]]. If 4 nu chi^2 < 1: theta_min u_x <= beta_x <= theta_ex u_x with
    theta_ex >= 0 >= theta_min the roots of q(l) = det(B - lG) = (1-4nu chi^2) l^2 - chi^2(1-2nu) l - nu chi^2/4.
    q(1/6) = (1 - chi^2(6+nu))/36, so theta_ex < 1/6 <=> chi^2 (6 + nu) < 1.
  * K2-CLOSE-EX: every use of COLB in K2-CLOSE+ is "beta <= theta u", so k = 2 is impossible if chi_X^2(6+nu_X) < 1
    for X = Y or Z; with nu <= 1 - chi^2 this holds whenever chi_X < (3 - sqrt5)/2 = 0.381966...
  * COLB-EX+: column identity + 3.86(e) second bound: for n_x >= 4, delta_x = n_x - 3 - U_x > 0, U_x < 1:
    6 c_x delta_x/(9 - n_x + U_x) <= theta_ex u_x.
  * global budget: c_x delta_x (1 - U_x) <= chi^2 |b_x|^2/4 for every x with U_x <= 1.
  * extension of K2 beyond theta = 1/6: steps break near theta ~ 0.17-0.18 (not pursued).
- PAUSE: session paused externally after ~36 min of working time (19:34-20:10). RESUMED Sat Dec 26 06:38 UTC.
  Remaining working time 64 min -> NEW DEADLINE Sat Dec 26 07:40 UTC.
- 06:43 check_colbex.py (+ check_colbex.log) ALL PASS: (A) 4000 random (nu, chi), nu + chi^2 <= 1: theta_ex closed form
  = top generalized eigenvalue of (B, G) to 3.3e-15 (rel), theta_min to 4.7e-15; random complex t: max (beta -
  theta_ex u)/|t|^2 = -3.6e-12, (theta_min u - beta) <= -5.8e-13; sharp at the eigenvector (1.1e-14); q(1/6) identity
  2.8e-17; 0 mismatches of [theta_ex < 1/6] vs [chi^2(6+nu) < 1]; theta_ex <= round-8 theta* always.
  (B) 600 (model, X) pairs of synthetic eight-plane tails (round-8 builder, r = 3,4,5): G_X 3.8e-14, phi-vector
  1.2e-14, u = t*Gt 5e-13, beta <= theta_ex u (max -7.4e-7), omega <= 1, 3.101(g) holds (8e-15 = equality cases).
  (C) 2e5 synthetic column data (Lambda as in the proof of 3.86(e)): COLB-EX+ inequality never violated (max rel.
  -1.7e-7), degree cost beta/c >= 6(n-4)/(10-n) never violated. (D) threshold chi_* = (3-sqrt5)/2 confirmed by the
  sign of sup_{nu <= 1-chi^2} theta_ex - 1/6 at chi_* -+ 1e-7.
  NOTE: the "global budget" c delta (1-U) <= chi^2|b|^2/4 is just 3.118(d) (trivial for n <= 3): NOT a new claim.
- 06:46-06:48 NEW k = 1 STRUCTURE (PROVED by hand, checked). Setting k = 1: a1 the rigid event, X_1 = N_X(a1) (4 events,
  mass 1/3, sum u = 1), X_0 = X - X_1 (7 events, mass 2/3, sum u = 1), A_0 = A - {a1} (9 events, sum u = 1).
  * K1-SPLIT: for a in A_0: sum_{N_X(a) cap X_1} c_x(3 + conj(r_a) f_x) = 1/4 and sum_{N_X(a) cap X_0} c_x(3 + conj(r_a)
    f_x) = 3/4. [(T2) of Lemma 3.68 for the pair (a, a1): sum_{N(a) cap N(a1)} c_x conj(w_ax) w_a1x = 3/4 + (nu - 1/4)
    conj(r_a) r_a1, with r_a1 = 0, w_a1x = 3; row sum sum_{N(a)} c_x conj(w_ax) = 1 (<g_a|psi> = s_a).] So
    e_a = |N_X(a) cap X_1| >= 1 and d_a = |N_X(a) cap X_0| >= 1.
  * K1-DREQ: d_a = 1 => rho_a >= 45/4 (u_a >= 5/9); d_a = 2 => rho_a >= 9/16 (u_a >= 1/17); constants sharp for the
    inequalities used. Hence at most one a in A_0 has d_a = 1.
  * K1-TWIN: if N_X(a) cap X_1 = {x} then conj(r_a) f_x = 1/(4c_x) - 3 (real), so all a in A_0 whose only X_1-neighbour
    is x have the same r_a (H8-PHI0: f_x != 0), the same c_a, u_a, and parallel y_a.
  * K1-COUNT: sum_{x in X_1} delta_x = sum_{a in A_0} (e_a - 1)(1 - u_a) >= 0 and sum_{x in X_0} delta_x =
    sum_{a in A_0} d_a (1 - u_a) - 21 (delta_x = n_x - 3 - U_x).
  checks: check_k1_rlz.py/.log (K1-SPLIT on the rlz.py rank-one cases, 2160 (a, a1) pairs, 3.3e-15; row sum 3.8e-15;
  d_a >= 1 always; d_a in {3,4,5} there, so K1-DREQ only by algebra); check_k1dreq.py/.log (2e5 samples each: d = 1
  smallest rho 11.2509 vs 45/4, d = 2 smallest 0.5663 vs 9/16, extremal cases attain the constants to 2e-15; K1-TWIN).
- 06:50 region_k2.py/.log (numerical guidance only): the k = 2 region left open by K2-CLOSE-EX covers 74.7% of the
  (nu_Y, nu_Z) triangle (with chi's at their 3.101(g)/omega maxima); min nu there 0.0423 (proved bound 0.0371), max
  nu_Y + nu_Z 0.958 (proved bound 27/28). So the large-chi k = 2 case is the bulk, not a corner.

## FINAL REPORT (written 06:51-07:05 UTC Dec 26; working-time deadline 07:40)

### Outcome
H8 is NOT excluded. New PROVED results: COLB-EX (sharp column constant), K2-CLOSE-EX (k = 2 closed on the exact
region chi_X^2(6 + nu_X) < 1, X = Y or Z; in particular chi_X < (3 - sqrt5)/2 = 0.381966), K2-OPEN-REGION (what is left
of k = 2 satisfies chi_Y, chi_Z >= (3-sqrt5)/2, nu_Y, nu_Z > (1 - sqrt(6/7))/2 = 0.0371, nu_Y + nu_Z < 27/28),
COLB-EX+ and its degree-cost table (any k), and the first k = 1 structure: K1-SPLIT, K1-DREQ, K1-TWIN, K1-COUNT.

### Claims (full proofs; all identities checked numerically as stated)
PRIOR-K2THETA (round-8 K2-CLOSE+, verified; referee remark in round8/verify-h8close/VERDICTS.md). The proof of
  K2-CLOSE+ uses COLB only in the form beta_x <= theta u_x for all x in X (beta_x = chi Re(conj(phi_x) b_x)), i.e. through
  the column identity c_x(n_x - 3 - U_x) + (1 - U_x)|phi_x|^2 = beta_x (3.86(d)) giving n_x - 3 - U_x <= theta rho_x -
  (1 - U_x)|phi_x|^2/c_x, and only needs theta < 1/6 (K2-SUB: theta < 158/399; K2-SUB+(iii)/entry 14: theta < 1/3,
  <= 1/4; K2-X0COL corollary: theta < 1/3; K2-RESID(b): U_x0 >= 1 - 3 theta > 1/2; K2-P2: certificate/hand chain at
  theta = 1/6, monotone in theta; K2-R: first form at x0). Hence K2-CLOSE+ holds with any theta < 1/6 satisfying
  beta <= theta u on X.
COLB-EX (PROVED). X in {Y,Z}, 4 nu chi^2 < 1 (fails only if nu = chi^2 = 1/2). With t_x = (a_x, b_x),
  beta_x = t*Bt, B = [[0, chi sqrt(nu)/2],[chi sqrt(nu)/2, chi^2]], u_x = t*Gt, G = [[1, 2 sqrt(nu)chi],[.,1]] > 0:
  theta_min u_x <= beta_x <= theta_ex u_x, theta_ex/min = [chi^2(1-2nu) +- sqrt(chi^4(1-2nu)^2 + nu chi^2(1-4nu chi^2))]
  /(2(1 - 4 nu chi^2)), the roots of q(l) = det(B - lG) = (1-4nu chi^2)l^2 - chi^2(1-2nu)l - nu chi^2/4; best possible for
  t in C^2 (generalized eigenvectors). q(1/6) = (1 - chi^2(6+nu))/36, q(0) = -nu chi^2/4 <= 0, so theta_ex < 1/6 iff
  chi^2(6 + nu) < 1.  Proof: beta = chi Re((sqrt(nu) conj a + chi conj b) b) = t*Bt (B real symmetric); for G > 0 the
  extreme values of the Rayleigh quotient t*Bt/t*Gt over C^2 - 0 are the eigenvalues of G^{-1/2}BG^{-1/2}, i.e. the
  roots of det(B - lG); expanding gives q. G > 0 as 2 sqrt(nu)chi <= nu + chi^2 = omega <= 1 with equality only at
  nu = chi^2 = 1/2. Checks: check_colbex.py (A),(B).
K2-CLOSE-EX (COMPUTER-ASSISTED only through the inherited K2-P2 certificate). H8 with k = 2 is impossible if
  chi_X^2 (6 + nu_X) < 1 for X = Y or X = Z; since nu_X <= 1 - chi_X^2 this holds whenever chi_X < (3 - sqrt5)/2
  (chi^2(7 - chi^2) < 1 iff chi^2 < (7 - 3 sqrt5)/2). Equivalently (3.101(g)) k = 2 is impossible whenever
  4 nu_X'(1 - nu_Y - nu_Z)(6 + nu_X) < 1 - nu_X for X = Y or Z. Proof: COLB-EX + PRIOR-K2THETA. Checks: (A) 0 mismatches,
  (D) threshold sign test.
K2-OPEN-REGION (PROVED). If H8 has k = 2 then chi_X^2 >= 1/(6 + nu_X) > 1/7 for both X, hence chi_Y, chi_Z >= (3-sqrt5)/2,
  nu_Y, nu_Z in ((1 - sqrt(6/7))/2, (1 + sqrt(6/7))/2) = (0.0371, 0.9629), and nu_Y + nu_Z < 27/28.  Proof: 3.101(g):
  chi_X^2 <= 4 nu_X'(1 - nu_Y - nu_Z)/(1 - nu_X) <= 4 nu_X'(1 - nu_X') (as (1-nu_X-nu_X')/(1-nu_X) = 1 - nu_X'/(1-nu_X)
  <= 1 - nu_X'), so nu_X'(1 - nu_X') > 1/28. Multiplying 1 - nu_Y - nu_Z > (1 - nu_X)/(28 nu_X') for X = Y, Z and using
  (1-nu_Y)(1-nu_Z) >= nu_Y nu_Z gives (1 - nu_Y - nu_Z)^2 > 1/784. Check: region_k2.py (0.0423 >= 0.0371, 0.958 <= 27/28).
COLB-EX+ (PROVED, any k). For x in X with n_x >= 4: 6 c_x (n_x - 3 - U_x) <= theta_ex,X u_x (9 - n_x + U_x).
  Hence n_x = n >= 5 forces theta_ex rho_x >= 6(n-4)/(10-n) (with 3.86(e) also rho_x >= rho_n = 1, 49/15, 25/3, 24, 120),
  and n_x = 4 forces 1 - U_x <= theta_ex rho_x (5 + U_x)/6. If theta_ex,X < 1/6: n_x = 5,6,7,8,9 needs u_x > 4/9, 2/3,
  4/5, 8/9, 20/21; as sum_X u = 2, X has at most four events with n_x >= 5 and at most two with n_x >= 6.
  Proof: delta = n - 3 - U. If U < 1: 3.86(e) gives c delta^2 = Phi^2 Psi^2 <= Phi^2 c(9-n+U)(1-U), so (1-U)Phi^2 >=
  c delta^2/(9-n+U) and beta = c delta + (1-U)Phi^2 >= c delta (9 - n + U + delta)/(9-n+U) = 6 c delta/(9-n+U); combine
  with beta <= theta_ex u (COLB-EX). If U = 1: n = 4 gives delta = 0; n >= 5 is impossible (Psi = 0 forces delta = 0).
  delta/(9-n+U) is decreasing in U, minimum (n-4)/(10-n) at U = 1. u = rho/(9+rho). Checks: check_colbex.py (C).
K1-SPLIT (PROVED). k = 1, a1 rigid, X_1 = N_X(a1) (|X_1| = 4, m = 1/3, sum u = 1; 3.102(e), 3.118(c)), X_0 = X - X_1
  (7 events, mass 2/3, sum u = 1), A_0 = A - {a1} (9 events, sum u = 1). For a in A_0:
  sum_{x in N_X(a) cap X_1} c_x(3 + conj(r_a) f_x) = 1/4, sum_{x in N_X(a) cap X_0} c_x(3 + conj(r_a) f_x) = 3/4.
  In particular e_a := |N_X(a) cap X_1| >= 1, d_a := |N_X(a) cap X_0| >= 1.  Proof: (T2) of Lemma 3.68 gives <g_a|Pi_X|
  g_a'> = (3/4)s_a s_a' + (nu - 1/4) conj(lam_a) lam_a'; with M_ax = s_a s_x conj(w_ax), w_ax = 3 + r_a conj(f_x), this
  is sum_{N(a) cap N(a')} c_x conj(w_ax) w_a'x = 3/4 + (nu - 1/4) conj(r_a) r_a'; for a' = a1: r_a1 = 0, w_a1x = 3. The row
  sum sum_{N(a)} c_x conj(w_ax) = 1 is <g_a|psi> = s_a = sum_x M_ax s_x. Subtract. Checks: check_k1_rlz.py (general
  form on the rlz.py rank-one cases: 2160 pairs, 3.3e-15).
K1-DREQ (PROVED). k = 1, a in A_0: d_a = 1 => rho_a >= 45/4 (u_a >= 5/9); d_a = 2 => rho_a >= 9/16 (u_a >= 1/17). So at
  most one a in A_0 has d_a = 1. Proof: real part of K1-SPLIT (X_0): 3m + Re(conj(r_a) sum c_x f_x) = 3/4 with m =
  sum c_x <= d/9 < 1/4, and c_x|f_x| = s_x|phi_x| <= sqrt(c_x(1 - 9c_x)) (3.101(a)). d = 1: rho >= (3/4 - 3c)^2/(c(1-9c))
  >= 45/4 (with p = 3c: 3(3/4-p)^2 - (45/4)p(1-3p) = (147/4)(p - 3/14)^2 >= 0). d = 2: Cauchy-Schwarz sum sqrt(c_i(1-9c_i))
  <= sqrt(2m - 9m^2), so rho >= (3/4 - p)^2/(p(2/3 - p)), p = 3m in (0, 2/3], and (3/4-p)^2 - (9/16)p(2/3-p) =
  (25/16)(p - 3/5)^2 >= 0. Checks: check_k1dreq.py (minima 11.2509, 0.5663; extremal cases attain 45/4, 9/16).
K1-TWIN (PROVED). k = 1: if N_X(a) cap X_1 = {x} (a in A_0) then conj(r_a) f_x = 1/(4c_x) - 3 is real, c_x != 1/12, and
  rho_a >= (1 - 12c_x)^2/(16 c_x(1 - 9c_x)); all a in A_0 whose only X_1-neighbour is x have the same r_a, hence the same
  c_a = 1/(9 + rho_a) and identical y_a. Proof: K1-SPLIT (X_1) with one term; f_x != 0 by H8-PHI0; r_a = 0 would make a
  rigid; |f_x|^2 = Phi_x^2/c_x <= (1 - 9c_x)/c_x.
K1-COUNT (PROVED). k = 1: sum_{x in X_1} delta_x = sum_{a in A_0}(e_a - 1)(1 - u_a) >= 0 and sum_{x in X_0} delta_x =
  sum_{a in A_0} d_a(1 - u_a) - 21. With COLB-EX: sum_{A_0}(e_a - 1)(1-u_a) <= theta_ex sum_{x in X_1, n_x >= 4} rho_x.
  Proof: double count sum_{a in A_0} e_a(1 - u_a) = sum_{x in X_1}(n_x - 1 - U_x) (u_a1 = 0) = 8 + sum delta and
  sum_{A_0}(1-u_a) = 8; for X_0, N_A(x) is in A_0. delta_x <= theta rho_x from beta <= theta u and (1-U)Phi^2 >= 0.

### Dead ends
1. Per-event column bounds cannot close k = 2 for large chi: the tail geometry allows min(theta_ex,Y, theta_ex,Z) up to
   about 2.30 (theta_region.py); the open k = 2 region is 75% of the (nu_Y, nu_Z) triangle (region_k2.py).
2. S18 deficiency-vector transfer: P(N_A(x)) = 18|R_x|^2 - 2U_x(1-U_x) is COL-CS in disguise.
3. Perturbative (nearly rigid) counting: needs u ~ 1e-3.
4. Mass-weighted sums (sum_X c_x delta_x = sum_A u_a Q_a - nu; sum_X beta_x = chi^2) are tautological.
5. Extending the K2-CLOSE+ chain past theta = 1/6: steps break at theta ~ 0.17-0.18 (U_x0 > 1/2 needs theta < 2/11;
   K2-R needs (3 theta - 1/4)(108 theta - 5) < 4; K2-P2 ~ 0.18): negligible gain in chi.
6. "Global budget" c delta (1-U) <= chi^2|b|^2/4 for all x is 3.118(d) (trivial for n <= 3): not new.
7. Pure counting for k = 1: the natural X_0-degree 21/8 is not an integer, but sum_{X_0} delta_x (n = 3 events have
   delta = -U < 0, heavy-tail events delta > 0) absorbs the slack; no contradiction from K1-COUNT + K1-DREQ alone.
8. The (y0, z0) entry of 3.119(d) in k = 2 (t_y0* Gamma t'_z0 = 1/12 + 2 sum_{N_0^Y cap N_0^Z} conj(M) M) is not
   decisive without tail control.

### Remaining sub-cases (exact)
| case | status |
| k = 2, chi_X^2(6 + nu_X) < 1 for X = Y or Z (e.g. chi_X < 0.381966) | EXCLUDED (K2-CLOSE-EX) |
| k = 2, chi_X^2(6+nu_X) >= 1 for both X (then chi_X >= 0.381966, nu_X in (0.0371, 0.9629), nu_Y+nu_Z < 27/28) | OPEN |
| k = 1 | OPEN; K1-SPLIT/DREQ/TWIN/COUNT: e_a, d_a >= 1, <= 1 event with d_a = 1 (u >= 5/9), d_a = 2 costs u >= 1/17, twins over X_1 |
| k = 0 | OPEN; COLB-EX+, 3.86(e), 3.118(c),(d), 3.119 |

### Next ideas
1. k = 1 twins: if e_a = 1 for all a in A_0 then A_0 splits into twin classes G_x (x in X_1) with m(G_x) = 8c_x/3,
   delta_x = 24c_x - 2, sum_{X_1} c_x r_x = 0, sum_{X_1} m(G_x)|r_x|^2 = 1 (frame sum_{A_0} y y* = diag(8,1)); twins a, a'
   satisfy sum_{N(a) - N(a')}|M_ay|^2 = 1/4 by (3P). K1-COUNT says this extreme is forced up to theta_ex sum rho.
   (Derived at the end, NOT checked: do not cite.)
2. k = 2 large chi: Y and Z jointly via 3.119(c) (pi(y0) in Z_0, pi^{-1}(z0) in Y_0, pi(Y_1) in Z_2 u Z_0,
   pi(Y_2) in Z_1 u Z_0) and the rank-3 identity 3.119(d) on the zero block ({y0} u Y_1) x ({z0} u Z_1) of Y_YZ.
3. k = 0: COLB-EX+ degree costs + 3.119(c) (n_y + n_pi(y) <= 10) + 3.118(c) degree sum >= 54.
- 06:53-07:00 K1-EXTREME (PROVED, checks below): in k = 1 the configuration "every a in A_0 has exactly one
  X_1-neighbour" (E_X := sum_{A_0}(e_a - 1)(1 - u_a) = 0) is IMPOSSIBLE, for each X in {Y, Z}.
  Proof sketch: twin classes G_x (x in X_1) partition A_0; (C) at x (N_A(x) = {a1} u G_x, y_a = s_a(3, r_x),
  M_ax = s_a s_x/(4c_x)) gives m(G_x) = 8c_x/3 and sqrt(nu) a_x = (2/3) s_x r_x; phi_x = s_x kappa_x r_x/rho'_x
  (rho'_x = |r_x|^2 = 3g_x/(8c_x) - 9), so cross_x := 4 sqrt(nu) chi Re(conj(a_x) b_x) = 4 Re(conj(sqrt(nu)a_x)(phi_x -
  sqrt(nu)a_x)) = (8/3)c_x rho'_x(kappa_x/rho'_x - 2/3) = (2/3)(1 - g_x + 12c_x); sum over X_1: (2/3)(4 - 9 + 4) = -2/3.
  Hence sum_{X_1}|t_x|^2 = sum_{X_1}u - sum cross = 1 + 2/3 = 5/3, so sum_{X_0}|t_x|^2 = 2 - 5/3 = 1/3 (frame), but
  sum_{X_0}u_x = 1 <= lambda_max(G) sum_{X_0}|t|^2 = (1 + 2 sqrt(nu)chi)/3 <= 2/3. Contradiction.
  General tool (any k, x in X): cross_x = 4U_x(1-U_x)Phi_x^2 - 4c_x delta_x(1 - 2U_x) - 36 c_x|R_x|^2 (from sqrt(nu)a_x =
  3 s_x R_x + U_x phi_x and COL-CS s_x R_x conj(phi_x) = -c_x delta_x/3), sum_X cross_x = 0, and for k = 1:
  sum_{X_1} cross_x >= 1/(1 + 2 sqrt(nu)chi) - 1 >= -1/2 (i.e. sum_{X_1}|t|^2 <= 3/2).
- 06:56 checks: check_cross_rlz.py/.log: second row of (C) <l|g_x> = 3 s_x R_x + U_x phi_x (4.0e-15) and the cross_x
  formula (1.3e-14) on 387 events of the rlz.py rank-one cases; check_k1ext.py/.log: K1-EXTREME chain on 3000 synthetic
  twin configurations (cross_x = (2/3)(1 - g + 12c) to 5.6e-16, sum = -2/3 to 1.2e-15), (C) components, partitions.

## FINAL REPORT v2 (07:00 UTC; supersedes Outcome and table of the report above; claims there remain valid)

### Outcome
H8 is NOT excluded. PROVED this round: COLB-EX, K2-CLOSE-EX (k = 2 closed iff-region chi_X^2(6 + nu_X) < 1 for X = Y
or Z, e.g. chi_X < (3 - sqrt5)/2), K2-OPEN-REGION, COLB-EX+ (degree costs, any k), CROSS (tail-norm tool, any k), and
for k = 1: K1-SPLIT, K1-DREQ, K1-TWIN, K1-COUNT and K1-EXTREME (the configuration in which every non-rigid A-event
has a single neighbour in N_X(a1) is impossible, for each X).
Additional claims (proofs in the 06:53 entry; restated):
CROSS (PROVED, any k). For x in X: sqrt(nu) a_x = 3 s_x R_x + U_x phi_x (second row of (C), 3.117(c)/3.86(e)), so
  cross_x := 4 sqrt(nu) chi Re(conj(a_x) b_x) = 4 Re(conj(sqrt(nu)a_x)(phi_x - sqrt(nu)a_x))
  = 4U_x(1 - U_x)Phi_x^2 - 4c_x delta_x(1 - 2U_x) - 36 c_x |R_x|^2  (COL-CS: s_x R_x conj(phi_x) = -c_x delta_x/3),
  |t_x|^2 = u_x - cross_x, sum_X cross_x = 0, and for every S in X:
  sum_{X-S} u_x/(1 + 2 sqrt(nu)chi) <= sum_{X-S}|t_x|^2 = 2 - sum_S |t_x|^2.
K1-EXTREME (PROVED). k = 1, X in {Y, Z}: not every a in A_0 has e_a = 1. Equivalently (K1-COUNT) sum_{x in X_1} delta_x
  > 0, so some x in X_1 has n_x >= 4. Moreover, in that hypothetical configuration one would have m(G_x) = 8c_x/3,
  delta_x = 24c_x - 2, rho'_x = 3g_x/(8c_x) - 9, nu_X >= 1/6, class sizes (3,2,2,2) or (3,3,2,1) - all moot.

### Remaining sub-cases (exact)
| case | status |
| k = 2, chi_X^2(6+nu_X) < 1 for X = Y or Z (e.g. chi_X < 0.381966) | EXCLUDED (K2-CLOSE-EX) |
| k = 2, chi_X^2(6+nu_X) >= 1 for both X (=> chi_X >= 0.381966, nu_X in (0.0371, 0.9629), nu_Y + nu_Z < 27/28) | OPEN |
| k = 1, all a in A_0 with exactly one X_1-neighbour (for X = Y or Z) | EXCLUDED (K1-EXTREME) |
| k = 1, otherwise | OPEN: for both X some a has e_a >= 2, some x in X_1 has n_x >= 4; d_a, e_a >= 1; <= 1 event d_a = 1 (u >= 5/9); d_a = 2 => u >= 1/17; twins; sum_{X_1}|t|^2 <= 3/2 |
| k = 0 | OPEN (COLB-EX+, CROSS, 3.86(e), 3.118, 3.119) |

### Next ideas (updated)
1. Quantitative K1-EXTREME: K1-COUNT gives sum_{A_0}(e_a - 1)(1 - u_a) = sum_{X_1} delta_x <= theta_ex sum_{X_1, n>=4} rho_x;
   for small theta the configuration is close to the excluded extreme one, where sum_{X_1}|t|^2 = 5/3 > 3/2. A
   perturbation bound on sum_{X_1} cross_x (CROSS) in terms of the shared events (e_a >= 2) would close k = 1 for small
   chi; the margin is 1/6 (or 1/(1 + 2 sqrt(nu)chi) - 1/3 exactly).
2. The same tail-norm argument for k = 2 (S = N_X(a1) u N_X(a2) or X_1, X_2 separately) and for any rigid-free subset
   with known u-sum; for k = 0 use S = N_X(a) for the heaviest a (row identity) - untested.
3. k = 2 large chi: Y and Z jointly via 3.119(c),(d) as in the first report.
- 06:58 exploration stopped (a general k = 1 version of K1-EXTREME needs sum_{X_1} cross_x < 1/(1+2 sqrt(nu)chi) - 1;
  the identities tried (X-side (T2): ||m_x||^2 = (1 - c_x - |t_x|^2)/4 + nu|a_x|^2, giving the equivalent form
  sum_{x in X_1} sum_{a in A_0}|M_ax|^2 >= 13/24 + nu sum_{X_1}|a_x|^2, which the extreme case violates by 1/24) did not
  give a closed bound in the time left). Files of this round: NOTES.md, theta_region.py, check_colbex.py/.log,
  check_k1_rlz.py/.log, check_k1dreq.py/.log, check_k1ext.py/.log, check_cross_rlz.py/.log, region_k2.py/.log.
  Returning the report (FINAL REPORT v2 above + the claims of the first FINAL REPORT).
- 06:59 CORRECTION (wording): in K2-CLOSE-EX read "In particular (3.101(g)) k = 2 is impossible whenever
  4 nu_X'(1 - nu_Y - nu_Z)(6 + nu_X) < 1 - nu_X" (a sufficient condition), not "Equivalently".
  Remark for next round: in k = 2 the analogue of K1-EXTREME (every a in A_0 has a single neighbour in N_X(a1) and in
  N_X(a2)) dies at once (an x0-neighbour a would get r_a = 0), and the tail-norm count with S = X - X_0
  (sum_{X_0}|t|^2 >= 1/8, so sum_{X - X_0} cross_x >= -1/8) looks promising for large chi: with twin classes on X_1, X_2
  and |N_0| = 1 the formula gives sum_{X_1 u X_2} cross = -4/3 and cross_x0 <= |phi_x0|^2 <= 1/4. Not worked out
  (configurations with N_0-events adjacent to X_1 or X_2 change the formula).
- 07:00 (k = 2 frame inequalities, PROVED as part of CROSS, any chi): with K2-CLASSES u-sums, sum_{X_1} cross_x >= -5/8,
  sum_{X_1 u X_2} cross_x >= -1/4, sum_{X - X_0} cross_x >= -1/8 (complements carry |t|^2 >= u/(1 + 2 sqrt(nu)chi) >= u/2).
  A "twin-pure" x in X_1 (every A_0-neighbour a of x has N_X(a) cap N_X(a1) = {x}) has cross_x = (2/3)(1 - g_x + 12c_x)
  exactly as in K1-EXTREME; X_1 cannot be entirely twin-pure (N_0 is non-empty and N_0-events have X_1-neighbours,
  K2-CLASSES (d),(f)). Next round: bound cross_x at the non-twin-pure events. END OF WORK; returning.
