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

### entry 2 (12:25 UTC) R1-DEG4 (PROVED, checked) and the tail max-min for rank one (NUMERICAL so far)
R1-DEG4. A a 10-event context with r = 1 (any number of planes), all c > 0, Y another context, Z the third, l, h = El as
in 3.75. For w in Y put x_w = (s_w, phi_w) (phi_w = 2<h|g_w>), lambda_w = <l|g_w>, delta_w = lambda_w - phi_w,
n_w = |N_A(w)|, U_w = sum_{N_A(w)} u_a. Then
 (1) Lambda_{N_A(w)} x_w = (3s_w, lambda_w), Lambda_N = sum_{a in N} y_a y_a^*, y_a = (3s_a, lambda_a) unit in C^2,
     sum_A y_a y_a^* = diag(9,1)   [Lemma 3.59 with Omega = 4hh^*];
 (2) delta_w = -2<Pi_Z l|g_w> and sum_{w in Y}|delta_w|^2 = ||2 Pi_Y Pi_Z l||^2 = ||w_Y||^2 (= Delta_AY in the
     seven-plane case of (10,10,x), 3.97(c); = 0 under (T3));
 (3) if n_w >= 4 and U_w < 1: |delta_w|^2 >= 4 c_w (n_w - 3 - U_w)(1 - U_w) > 0; hence
     sum_{w in Y, n_w >= 4} 4 c_w (n_w - 3 - U_w)(1 - U_w) <= ||w_Y||^2.
Proof of (3): M = Lambda_N - diag(3,1) satisfies M x_w = delta_w e_2, M_11 = 9f_A(w) - 3 = n - 3 - U >= 1 - U > 0,
M_22 = U - 1 < 0. Row 1: M_11 s_w + M_12 phi_w = 0 with s_w > 0, so M_12 != 0 and phi_w = -M_11 s_w/M_12; row 2:
delta_w = conj(M_12) s_w + M_22 phi_w = (s_w/M_12)(|M_12|^2 + M_11|M_22|), so |delta_w| = s_w(|M_12| + M_11|M_22|/|M_12|)
>= 2 s_w sqrt(M_11 |M_22|) (AM-GM) >= 2 s_w sqrt((n-3-U)(1-U)).
Check: check_deg4.py on all test realizations (7 rank-one 10-event contexts, 175 events, 61 with n_w >= 4):
(1) to 4.4e-15, (2) to 1.3e-15 / 1.7e-30, (3) min slack ~0 (equality at U_w = 1); (F3) on all events to 1.0e-14.
TAILS (NUMERICAL, tails_r1.py, tails_r1b.py): rank-one seven-plane tails are the family (a, beta, nu_BC, nu_C) with
(i) tau^2 <= nu_BC (nu_C - 3a/4) [= for x = 10], (ii) (beta + tau)^2 <= (1 - nu_BC)(1 - nu_C - a/4), tau = 3a/(8beta).
max over it of min(theta_AB, theta_AC, theta_BC) = 0.370670 (all three equal; a = 0.1823, beta = 0.2945,
nu_BC = 0.6207, nu_C = 0.2234), the same for x = 10, 11, 12; max min(theta_AB, theta_AC) ~ 0.453. To be proved.

### entry 3 (12:36 UTC) R1-TAIL (PROVED, analytic) and consequences R1-CONS (PROVED)
Inputs: theta_AX^2 = (nu_X - 1/4)^2 + 3a/4 for X = B, C (3.78(d): kappa_8^2+kappa_9^2 = nu_X + 1/4, kappa_8 kappa_9 =
||P_{X1} l_perp||/2, nu_X = 3a/4 + ||P_{X1}l_perp||^2, so h_8 + h_9 = nu_X - 1/4, h_8 h_9 = -3a/16 < 0);
theta_BC = |nu_BC - 1/4| (3.84(b)); nu_B + nu_C <= 1 (3.74(d)); nu_X >= 3a/4 (3.78(c)); 0 < a <= 1/3 (3.78(a),(f));
0 < nu_BC < 1 (3.84(b)); (ii) (beta + tau)^2 = nu_B + tau^2 <= (1 - nu_BC)(1 - nu_C - a/4) [b' = w + w', l_perp = q + q',
w = P_{C1}b', q = P_{C1}l_perp, <w|q> = -tau (3.78(f)), so <w'|q'> = beta + tau and Cauchy-Schwarz in C_1^perp], and
(beta + tau)^2 >= 4 beta tau = 3a/2.
R1-TAIL. (a) theta_AB < 3/4 and theta_AC < 3/4. (b) min(theta_AB, theta_AC) <= sqrt5/4 = 0.5590 < 7/12.
(c) min(theta_AB, theta_BC) < 2/5; for x = 10 also min(theta_AC, theta_BC) < 2/5 (B <-> C symmetry of 3.78 for x = 10).
Proofs. (a) nu_B <= 1 - nu_C <= 1 - 3a/4; if nu_B >= 1/4, theta_AB^2 <= (3/4 - 3a/4)^2 + 3a/4 = 9/16 - 3a/8 + 9a^2/16
< 9/16; if nu_B < 1/4, theta_AB^2 < 1/16 + 1/4. Same for C. (b) If both > sqrt5/4: (nu_X - 1/4)^2 > 5/16 - 3a/4 >= 1/16,
so (nu_X >= 0) nu_X > 1/2 for X = B and C, against nu_B + nu_C <= 1. (c) If theta_AB, theta_BC >= 2/5: nu_BC >= 13/20,
3a/2 <= (beta+tau)^2 <= (7/20)(1 - nu_C - a/4) <= (7/20)(1 - a), so a <= 7/37, eps := 3a/4 <= 21/148 < 4/25, and
nu_B <= (beta+tau)^2 <= 7/20. With r = sqrt(4/25 - eps) >= sqrt(67/3700) = 0.13457, nu_B <= 7/20 < 1/4 + r forces
nu_B <= 1/4 - r, i.e. g(eps) = eps + sqrt(4/25 - eps) <= 1/4 (nu_B >= eps); g is decreasing on [0, 4/25)
(g' <= 1 - 1/(2 * 2/5) < 0), so g(eps) >= g(21/148) = 0.141892 + 0.134566 = 0.276458 > 1/4: contradiction.
NUMERICAL (tails_r1b.py, tails_pairs.py): sup min(theta_AB, theta_BC) = sup min(all three) = 0.37067 (x = 10, 11, 12);
sup min(theta_AB, theta_AC) ~ 0.449-0.453; for x >= 11 min(theta_AC, theta_BC) reaches 0.68 (no analogue of (c)).
R1-CONS (PROVED from R1-TAIL and verified statements). Rank-one seven-plane case of (10,10,x), x <= 12, positive:
 (1) [R1-TAIL(a) + Prop 3.90(b)] for Y in {B, C} some a in A has sum_{y in N_Y(a)} (|N_A(y)| - 1) >= 5.
 (2) [R1-TAIL(b) + Prop 3.90(a)] (A,B) or (A,C) contains an event with >= 4 neighbours in the other context of the pair
     (in addition to the B-C degree >= 4 of Cor 3.85).
 (3) [R1-TAIL(c) + Prop 3.89(b), SEV3-COV(d)] def(A,B) > 7/15 and def(B,A) > 7/15, or def(B,C) > 7/15 (and def(C,B) > 7/15
     if x = 10); for that pair (W,X), kappa_X(W) > 0.5411 (0.75(8/9 - k) < 0.4(1/9 + k)), so an event of W shares
     X-neighbours with >= 5 others; and a D_X-independent I with |I| >= |N_D(I)| + 4, |N_D(I)| <= 3, |I| >= 5.
 (4) [R1-TAIL(c) + 3.97(g)] if theta_AB >= 2/5 then nu_BC < 13/20, so for x in {10, 11} some C-event has >= 4
     B-neighbours (3.97(g): nu_*(10) = 0.7770, nu_*(11) = 0.6582 > 13/20; nu_*(12) = 7/12 < 13/20, no conclusion), and for x = 10 also some B-event has >= 4 C-neighbours.
