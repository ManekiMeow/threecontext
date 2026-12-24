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

### entry 5 (18:47 UTC) exact column/row budgets for (A,B) [derivations; checks in entry 7]
Exact degree formula for b against the rank-one context A (|A| = 10: c_a = (1-u_a)/9, so n_b = 9 f_A(b) + U_b, U_b = sum_{a~b}u_a):
 (E1) c_b (n_b - 3 - U_b) = |phi_b|^2 U_b - conj(phi_b) lam_b   [3.75(d) rewritten], lam_b = (phi_b + gamma y_b)/2,
      u_b = |phi_b|^2 + (1-gamma^2)|y_b|^2, 0 <= U_b <= 1.
 Sum: 9 M_AB = 3 - nu_B + sum_b |phi_b|^2 U_b,  M_AB = sum_{a~b} c_a c_b.
Covering identities with weights: for each a, sum_{b ~ a}(n_b - 1) >= 9 - d(a), d(a) = degree of a in D_B^A; weight by u_a:
 (E2) sum_b U_b (n_b - 1) >= 9 - sum_a u_a d(a);  unweighted: sum_b n_b(n_b - 1) >= 90 - 2 e(D_B^A).
heuristic scores (pmap.py, pmap2.py): with (*) alone the count excludes about 70% of the (10,10,10) shape space; the exact (E1)
with the budget sum_b U_b = sum_a u_a n_a is much stronger for the pairs containing A.  Next: LP over event types.

### entry 6 (18:52 UTC) LP over event types for (A,B): DEAD END as a proof (guidance)
lp_ab.py / lp_ab2.py: with exact (E1), all quadratic sum rules, count 10, U-budgets, (*) and the per-event reach inequality
  (R) sum_{b~a} (F_b - w_a) >= 9 - w_a - unc(a), F_b = 9 f_A(b), w_a = 9c_a,
the type-LP is FEASIBLE for essentially every shape.  Its optimum uses one 'heavy' event a_0 and one b_0 with u near 1
(probability near 0) and otherwise rigid events with n = 4, U = 1.  Typical-value heuristics (all c near 1/10) do exclude about
85-90% of the shapes, but a proof needs a robust version of Theorem 3.1 (near-rigid contexts) first.  So counting alone is
not a proof in the present form.  NOT claimed.

### entry 7 (18:52 UTC) NEW IDEA: disjoint A-neighbourhoods on B-C edges
b ~ c => N_A(b), N_A(c) disjoint => U_b + U_c <= sum_A u = 1, f_A(b) + f_A(c) <= 1, n_b + n_c <= 10.  With (E1),
 (E1') 2U_b - 1 = (2 n_b - 7 + gamma Phi_b r_b)/(1 + Phi_b^2),  Phi = phi/s, r = y/s.
So a b with >= 4 A-neighbours and gamma Phi_b r_b > -1 is never adjacent to a c of the same kind.
Sum rule: sum_b c_b(1+Phi_b^2)(2U_b-1) = 2 sum_a f_B(a) - 7 + gamma_B delta_B, and gamma_B delta_B + gamma_C delta_C > 0 iff nu < 1/4.

### entry 8 (time stamp below) RIGOROUS PIECES (proofs in the final report)
S2-BUDGET (any realization, any two contexts X,Y): with D_x = 2Re<g_x|Pi_Y E|g_x> - 4||Pi_Y E g_x||^2, P_XY := -sum_x D_x = -sum_y D_y
  = 4 tr(Pi_X E Pi_Y E) - 2 Re tr(Pi_X Pi_Y E): f_Y(x) < 1, D_x <= c_x(6 - 4/(1-f_Y(x))), sum_x c_x/(1-f_Y(x)) <= 3/2 + P/4,
  9 M_XY = 3 + P - 4 sum_{x !~ y}|<g_x|E|g_y>|^2, 1/tr(Pi_X Pi_Y) <= M_XY <= (2+P)/(6+P).
S2-SHAPE: P_AB = gamma_B^2 - nu_B, P_AC = 4||Pi_C h||^2 - nu_C, P_BC = 4 nu_B nu_C - (3/2)alpha^2 (any |C|); closed column defect.
S2-SPARSE: nu <= 1/2 => D_C^B has at most 8 edges; sum_c C(n_c,2) >= 37 (n_c = |N_B(c)|).
S2-DEG34 (any two 10-event contexts X,Y): degrees |N_X(y)| in {3,4}, |N_Y(x)| <= 4; e = # pairs of X without common
  Y-neighbour.  e = 0 => P_XY > 1/9;  e <= 2 => P_XY > 0.  (counting + 9M <= 3+P + no exact cover of K_10 by five 4-sets
  and five 3-sets).
Thu Dec 24 18:57:17 UTC 2026
