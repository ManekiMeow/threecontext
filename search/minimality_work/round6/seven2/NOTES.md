# round6 / seven2 : close rank one in (10,10,x)

START: 2026-12-24 17:51 UTC
DEADLINE: 2026-12-24 19:01 UTC (70 minutes working time)

## Log

- 17:51 started; reading CONTEXT2..6, exclusions/13, round5/seven notes.

### entry 1 (18:04 UTC; the stamp first written here, 18:10, was a wrong guess) setup recalled (all from verified Prop 3.78, SEV-*; notation)
(10,10,x), x in {10,11,12}; A rank one, seven planes T_1..T_7, R = (C psi + T)^perp = N (+) R',
N = span(m, phat), y_N = m/2 + (sqrt3/2)phat (in S_B), z_N = m/2 - (sqrt3/2)phat (in S_C), <y_N|z_N> = -1/2;
l = alpha phat + l_perp (alpha > 0), B_R = C y_N + C b', beta = <b'|l_perp> > 0, C_R = C z_N (+) C' (dim |C| - 9);
(S2): <b'|P_C' l_perp> = -tau, tau = 3alpha^2/(8beta); nu := nu_BC = ||P_C'b'||^2 in (0,1);
gamma = beta + 2tau, delta = beta - 2tau, nu_B = (3/4)alpha^2 + beta^2 = beta*gamma, nu_C = (3/4)alpha^2 + ||P_C'l_perp||^2.
Events: b: x_b = <y_N|g_b>, y_b = <b'|g_b>, lam_b = <l|g_b> = (sqrt3/2)alpha x_b + beta y_b, phi_b = 2lam_b - gamma y_b;
c: x_c = <z_N|g_c>, q_c = P_C' g_c, eta_c = <b'|g_c>, theta_c = <l_perp|q_c>, lam_c = <l|g_c> = -(sqrt3/2)alpha x_c + theta_c.
E g_b = lam_b l + y_b e_C (e_C = (P_C' - 1/2)b', <l|e_C> = -gamma/2); E g_c = lam_c l + (P_b' - 1/2) q_c
(entry-1 formulas for C and the frames were NOT yet checked when written; see entry 3 for the check).
Frames: A: (3s_a, lam_a) unit, sum = diag(9,1). B (rank 2, orthonormalised): Y_b = (3s_b, phi_b, sqrt(1-gamma^2) y_b),
sum Y Y^* = diag(9, Omega_B), Omega_B = [[gamma^2, sqrt(1-g^2) delta],[., 1-gamma^2]], det = 8(1-gamma^2) beta tau > 0.
For c: Lambda^B_{N_B(c)} x_c = z_c with x_c = (s_c, lam_c, (eta_c + gamma lam_c)/sqrt(1-g^2)),
 z_c = (3 s_c, lam_c - theta_c + delta eta_c, sqrt(1-g^2) eta_c).
Column defect of (C,B) (new closed form, derivation in entry 2):
 Delta_c = (1 - 4nu_B)|lam_c|^2 - Re(conj(lam_c)(2 beta eta_c + theta_c)).

### entry 2 (18:36 UTC) PAUSE NOTICE
Session paused externally from about 18:10 to 18:35 UTC. Working time used before the pause: 17:51-18:10 = 19 min.
REVISED DEADLINE = 19:26 UTC (51 minutes from 18:35).
Derivation of the column defect: Pi_B E g_c = lam_c v_1 + (eta_c/2) b', v_1 = Pi_B l = (sqrt3/2)alpha y_N + beta b';
||.||^2 = nu_B|lam_c|^2 + |eta_c|^2/4 + beta Re(conj(lam_c)eta_c); <g_c|Pi_B E g_c> = |lam_c|^2/2 - lam_c conj(theta_c)/2
+ beta lam_c conj(eta_c) + |eta_c|^2/2 (uses <y_N|g_c> = -x_c/2, -(sqrt3/2)alpha x_c = lam_c - theta_c); then
Delta_c = 2Re<g_c|Pi_B E g_c> - 4||Pi_B E g_c||^2 = (1-4nu_B)|lam_c|^2 - Re(conj(lam_c)(theta_c + 2 beta eta_c)).

### entry 3 (guidance numerics, d = 19 (10,10,10); model.py, lm.py, logs lm_*.log) [NUMERICAL, not a proof]
Shape space of (10,10,10): a = alpha^2, beta_B = <b'|l>, beta_C = |<c'|l>|, nu = <b'|c'>^2 with beta_B beta_C sqrt(nu) = 3a/8 and
(1-nu)(1-a) >= beta_B^2 + beta_C^2 + (3/4)a (equality iff d = 19).  model.py: rank 19, PSD, tr(ABC) = 0 (checked).
LM on the pair-level event equations G_xy <g_x|Pi_W|g_y> = 0: no solution found; best sum of squares 1.7e-4 for (B,C) alone
(1217 starts) and (A,B) alone (1217), 6.6e-3 for all three pairs (551).  The pair minima sit at the boundary of the shape
space (nu -> 1 for (B,C), nu_B -> 1 for (A,B), a -> 0), i.e. where the pair acquires a 2-dim intersection.

### entry 4 IDEA: covering count for the pair with the SMALL cosine
ALL three pairs have a one/two-line Gram matrix with 1/4 on the rest, and nu_B + nu_C + nu <= 1 - a/4 + a nu, so some pair has a
small cosine; there D is sparse (few uncovered pairs) and the pair must be COVERED by at most 10 neighbourhoods whose sizes are
limited by the row identity.  Row budget (from the row identity + Cauchy-Schwarz over the non-neighbours):
 (*)  sum_y c_y/(1 - f_X(y)) <= 3/2 + P/4,   P = P_XY := -sum_y Delta_y (same for X <-> Y),
 P_AB = gamma_B^2 - nu_B, P_AC = gamma_C^2 - nu_C, P_BC = 4 nu_B nu_C - (3/2)a.
 (**) sum_y C(n_y, 2) >= 45 - e(D_Y^X),  n_y = 9 f_X(y) + U_y, U_y = sum_{x ~ y} u_x in [0,1].
