# round8 / r1seven : rank one with seven common trine planes in (10,10,x)

Start (UTC): 2026-12-25 12:03:41
Deadline (UTC): 2026-12-25 13:33:41 (90 min working time)

## Log
- 12:03 started; reading CONTEXT2-8, exclusions/13 (3.52-3.104), round-7 seven3 notes.
- 12:12 read CONTEXT2-8, exclusions/13 Section 7 (3.73-3.78, 3.84-3.85, 3.89-3.91, 3.95-3.99), round7 seven3 NOTES + VERDICTS.
  Plan: write the full R-coordinates of the rank-one seven-plane case (l, m, p^, y_N, z_N, b', C_1), all three Gram
  blocks O^{AB}, O^{AC}, O^{BC} as Hadamard products (rank-2/3 kernels o adjacency), and look for event-level identities.

### entry 1 (12:15 UTC) coordinate model and closed forms (derived; to be checked numerically)
Setting: (10,10,x), A rank one, seven planes; notation of 3.78/3.84/3.97 (a = alpha^2, beta = <b'|l_perp>, tau = 3a/(8beta),
gamma = beta + 2tau, delta = beta - 2tau, w = P_{C1}b', nu = nu_BC). Event tail data:
 a in A: lambda_a = <l|g_a>, mu_a = <m|g_a> (lambda_a conj(mu_a) real);
 b in B: xi_b = <y_N|g_b>, omega_b = <b'|g_b>, lambda_b = (sqrt3/2)alpha xi_b + beta omega_b (conj(omega_b) lambda_b real);
 c in C: xi_c = <z_N|g_c>, theta_c = <l_perp|P_{C1}g_c>, eta_c = <b'|g_c>, lambda_c = -(sqrt3/2)alpha xi_c + theta_c.
 phi_x = 2<h|g_x>: phi_b = 2lambda_b - gamma omega_b, phi_c = 2lambda_c - theta_c + 2beta eta_c.
(F1) u_b = |phi_b|^2 + (1 - gamma^2)|omega_b|^2, gamma^2 = 4||Pi_B h||^2 <= 1 (so gamma <= 1).
(F2) Delta_A(g_b) = -Re[conj(phi_b)(lambda_b - gamma omega_b)]  (factored);  column identity in the form
     3c_b(1 - 3f_A(b)) = Re(conj(phi_b) lambda_b) - |phi_b|^2 U^A_b.
(F3) general: 4||Pi_Y Pi_Z g_x||^2 = 6c_x - Delta_Y(g_x) for every event x of X (any realization).
(F4) Pi_A(Pi_B + Pi_C)Pi_A = 2P + (1/2)(Pi_A - P - ll^*) + (nu_B + nu_C) ll^*  ((T2) for the union B u C; kappas cancel),
     and the A-row sum 3c_a(2 - 3f_B(a) - 3f_C(a)) = u_a(nu_B + nu_C - sum_{y in N_B(a) u N_C(a)} |phi_y|^2).
(F5) x = 10: D_A^B edges: (3/4)s_b s_b'' + conj(lambda_b)lambda_b'' - (1/4)conj(omega_b)omega_b'' = 0;
     D_C^B edges: (3/4)s_b s_b'' + (nu - 1/4)conj(omega_b) omega_b'' = 0; C symmetric (alpha -> -alpha, beta <-> beta_C).
(F6) x = 10: xi_c conj(omega_c) real in every dimension (Prop 3.75(e) for X = C): all three tails real up to phase.
