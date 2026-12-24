# round6 / seven2 : close rank one in (10,10,x)

START: 2026-12-24 17:51 UTC
DEADLINE: 2026-12-24 19:01 UTC (70 minutes working time)

## Log

- 17:51 started; reading CONTEXT2..6, exclusions/13, round5/seven notes.

### entry 1 (18:10 UTC) setup recalled (all from verified Prop 3.78, SEV-*; notation)
(10,10,x), x in {10,11,12}; A rank one, seven planes T_1..T_7, R = (C psi + T)^perp = N (+) R',
N = span(m, phat), y_N = m/2 + (sqrt3/2)phat (in S_B), z_N = m/2 - (sqrt3/2)phat (in S_C), <y_N|z_N> = -1/2;
l = alpha phat + l_perp (alpha > 0), B_R = C y_N + C b', beta = <b'|l_perp> > 0, C_R = C z_N (+) C' (dim |C| - 9);
(S2): <b'|P_C' l_perp> = -tau, tau = 3alpha^2/(8beta); nu := nu_BC = ||P_C'b'||^2 in (0,1);
gamma = beta + 2tau, delta = beta - 2tau, nu_B = (3/4)alpha^2 + beta^2 = beta*gamma, nu_C = (3/4)alpha^2 + ||P_C'l_perp||^2.
Events: b: x_b = <y_N|g_b>, y_b = <b'|g_b>, lam_b = <l|g_b> = (sqrt3/2)alpha x_b + beta y_b, phi_b = 2lam_b - gamma y_b;
c: x_c = <z_N|g_c>, q_c = P_C' g_c, eta_c = <b'|g_c>, theta_c = <l_perp|q_c>, lam_c = <l|g_c> = -(sqrt3/2)alpha x_c + theta_c.
E g_b = lam_b l + y_b e_C (e_C = (P_C' - 1/2)b', <l|e_C> = -gamma/2); E g_c = lam_c l + (P_b' - 1/2) q_c (checked below).
Frames: A: (3s_a, lam_a) unit, sum = diag(9,1). B (rank 2, orthonormalised): Y_b = (3s_b, phi_b, sqrt(1-gamma^2) y_b),
sum Y Y^* = diag(9, Omega_B), Omega_B = [[gamma^2, sqrt(1-g^2) delta],[., 1-gamma^2]], det = 8(1-gamma^2) beta tau > 0.
For c: Lambda^B_{N_B(c)} x_c = z_c with x_c = (s_c, lam_c, (eta_c + gamma lam_c)/sqrt(1-g^2)),
 z_c = (3 s_c, lam_c - theta_c + delta eta_c, sqrt(1-g^2) eta_c).
Column defect of (C,B) (new closed form, derivation in entry 2):
 Delta_c = (1 - 4nu_B)|lam_c|^2 - Re(conj(lam_c)(2 beta eta_c + theta_c)).
