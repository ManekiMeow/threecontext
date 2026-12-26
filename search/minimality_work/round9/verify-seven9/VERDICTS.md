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

