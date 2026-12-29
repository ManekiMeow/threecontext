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

### entry 3 (12:31 UTC) R1-TAIL (PROVED, analytic) and consequences R1-CONS (PROVED)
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

### entry 4 (12:36 UTC) R1-TAIL(d) COMPUTER-ASSISTED (exact rational B&B): min(theta_AB, theta_BC) < 0.371
Domain (necessary conditions only): D = {0 < a <= 1/3, 0 < beta <= 1 (beta <= ||l_perp|| = sqrt(1-a)), 0 < nu < 1 :
a + tau^2/nu + (beta + tau)^2/(1 - nu) <= 1} (= existence of nu_C with (i) nu_C >= 3a/4 + tau^2/nu and (ii)
nu_C <= 1 - a/4 - (beta+tau)^2/(1-nu)). bb_tail_r1.py (Fractions, monotone box bounds, no rounding):
 t = 3/8: PROVED with 1347 boxes; t = 371/1000: PROVED with 8379 boxes; t = 37/100: fails at the feasible point
 (a, beta, nu) = (0.18229, 0.30452, 0.62) where theta_AB = 0.37032, theta_BC = 0.37, g = 0.99999 (so sup in [0.3703, 0.371)).
For x = 10 the B <-> C symmetry gives min(theta_AC, theta_BC) < 0.371 as well.
Consequence (replaces 7/15 in R1-CONS(3)): def > 1 - (4/3)(0.371) = 0.5053 for (A,B) [both directions] or for (B,C)
[and (C,B) if x = 10]; the D-independent I has |I| >= |N_D(I)| + 4, |N_D(I)| <= 3, |I| >= 5, every event of I shares
Y-neighbours with >= 6 others, and delta(N_D(I)) > 0.5053 - 4/9 = 0.0609 if |I| = |N_D(I)| + 4; kappa_X(W) > 0.5579.

### entry 5 (12:38 UTC) R1-DD (PROVED): the A-side covering by B and C together
General identity (any realization, A any context with r = 1): Pi_A h = mu l with mu = <l|E|l> = <l|h> real, |mu| <= ||h||
= 1/2, and for a != a' in A:  <g_a|(Pi_B + Pi_C)|g_a'> = (3/2)s_a s_a' + mu conj(lambda_a) lambda_a'.
Proof: Pi_A(Pi_B + Pi_C)Pi_A = Pi_A(E + 3/2 + (3/2)P - Pi_A)Pi_A = Pi_A E Pi_A + Pi_A/2 + (3/2)P, and Pi_A E Pi_A =
(Pi_A h) l^* is Hermitian, so Pi_A h = mu l, mu = <l|h>. Take the (a,a') entry (<g_a|Pi_A|g_a'> = 0, <g_a|P|g_a'> = s_a s_a').
Seven planes: mu = nu_B + nu_C - 1/2 in (-1/2, 1/2] (nu_B >= 3a/4 > 0; nu_B + nu_C <= 1, 3.74(d)).
R1-DD. Rank-one seven-plane case of (10,10,x), x <= 12, positive. Call a pair of A doubly uncovered if it has neither a
common B-neighbour nor a common C-neighbour. Then
 (a) mu != 0 if a doubly uncovered pair exists, and every doubly uncovered pair has conj(r_a) r_a' = -K', r = lambda/s,
     K' = 3/(2mu), |K'| >= 3, |K'| > 3 if K' < 0;
 (b) the graph Z_A (a ~ a' iff conj(r_a) r_a' = -K') is disconnected and has at most 8 edges;
 (c) at least 37 pairs of A have a common neighbour in B or in C:  sum_{b in B} C(n_b,2) + sum_{c in C} C(n_c,2) >= 37,
     n_y = |N_A(y)|.
Proof. (a) For a doubly uncovered pair the left side of the identity is 0. (b) Literally the proofs of 3.97(e),(f) with
(B, b', K, nu_BC) replaced by (A, l, K', mu): the only inputs used there are sum_a c_a r_a = <l|psi> = 0,
sum_a c_a |r_a|^2 = ||l||^2 = 1 (both because l is a unit vector of S_A orthogonal to psi), |K'| >= 3 with strict
inequality for K' < 0, u(A) = 1 (|A| = 10), at most two rigid events in A (proof of Cor 3.62) and positivity. A connected
Z_A forces one class (impossible: m(A) rho = 0) or two classes with K' = 1 (impossible). The cost analysis (i)-(v) of
3.97(f) then gives e(Z_A) <= 8. (c) 45 - 8 = 37, and each covered pair is counted at least once on the left.
Check: check_dd.py on the 7 rank-one 10-event contexts of the test realizations: identity to 1.4e-15, Pi_A h = mu l and
||h|| = 1/2 to 7.2e-16, u_a = |lambda_a|^2 to 1.0e-14; mu = 1/2 in six contexts and -1/2 in one (no seven-plane instance,
no doubly uncovered pair occurs there, so (b), (c) have no event-level test).

### entry 6 (12:41 UTC) R1-TAIL(e),(f) COMPUTER-ASSISTED (exact rational B&B) and consequences
(e) bb_tail_r1c.py 1 3 777 1000: on D with nu_BC >= 0.777, theta_AB < 1/3 (227 boxes). [Fails for 3/10 near
    (a, beta, nu) = (0.1159, 0.2822, 0.777) with theta_AB = 0.3064; for nu >= 0.658 theta_AB reaches 0.3544, for
    nu >= 0.583 it reaches 0.3739 (so no gain for x = 11, 12 beyond (d)).]
    Consequence (x = 10): if every C-event has <= 3 B-neighbours, then nu_BC > nu_*(10) = 0.77706 (3.97(g)),
    theta_AB < 1/3, def(A,B) > 5/9 and def(B,A) > 5/9: the maximising D-independent I has |I| >= |N_D(I)| + 5,
    |N_D(I)| <= 2 (|I| >= 6 if N_D(I) is empty) and every event of I shares neighbours with >= 7 others. Symmetrically
    (x = 10) if every B-event has <= 3 C-neighbours, then theta_AC < 1/3 and def(A,C), def(C,A) > 5/9.
(f) x = 10: bb_tail_sum10.py 63 50: theta_AB + theta_AC + theta_BC < 1.26 (3775 boxes; nu_C = 3a/4 + tau^2/nu exactly,
    and nu_B + nu_C <= 1). The supremum is >= 5/4 (corners a, nu -> 0, beta -> 1 and a, beta -> 0, nu -> 1, both
    degenerate limits). Hence (3.89(b)) def(A,B) + def(A,C) + def(B,C) > 3 - (4/3)(1.26) = 1.32 (against 0.52 of
    3.99(c)), and the same with any choice of direction in each pair.
    For x in {11, 12} no such bound below 1.48: bb_tail_sum.py fails at a -> 0, beta = 1/8, nu = nu_C = 7/8, where
    (i) is slack (C_1 of dimension >= 2), theta sum ~ 0.234 + 0.625 + 0.625 = 1.484 (degenerate limit a -> 0).
(g) No pair is sparse (3.90(b)) in the rank-one seven-plane case: theta_AB, theta_AC < 3/4 (R1-TAIL(a)) and
    theta_BC = |nu_BC - 1/4| < 3/4. By SEV3-COV(d) with theta < 3/4, kappa_X(W) > 7/18, so in every pair (W, X) with
    |W| = 10 some event of W shares X-neighbours with >= 4 others.

### entry 7 (12:43 UTC) R1-DEG1 and the sharpened R1-DEG4' (PROVED, checked); R1-TRINE (PROVED)
Notation of R1-DEG4; M = Lambda_N - diag(3,1), M_11 = n - 3 - U, M_22 = U - 1, M_12 = sum_{a in N} 3 s_a conj(lambda_a).
R1-DEG1. If N_A(w) = {a}, then lambda_a != 0 and delta_w = -6 s_w s_a / conj(lambda_a); so |delta_w|^2 = 36 c_w c_a/u_a
>= 36 c_w c_a. Proof: M_11 = -2 - u_a != 0, so row 1 (M_11 s_w + M_12 phi_w = 0) forces M_12 = 3 s_a conj(lambda_a) != 0
and phi_w = (2 + u_a)s_w/(3 s_a conj(lambda_a)); row 2: delta_w = 3 s_a lambda_a s_w + (u_a - 1) phi_w
= s_w[(1 - u_a)u_a - (1 - u_a)(2 + u_a)]/(3 s_a conj(lambda_a)) = -2(1 - u_a)s_w/(3 s_a conj(lambda_a)) = -6 s_w s_a/conj(lambda_a)
(9c_a = 1 - u_a, u_a = |lambda_a|^2).
R1-DEG4'. If n_w >= 4 (and U_w < 1): |delta_w| = s_w(|M_12| + K_w/|M_12|), K_w = (n_w - 3 - U_w)(1 - U_w), and
0 < |M_12| <= T_w := sum_{a in N_A(w)} sqrt(u_a(1 - u_a)). Hence |delta_w| >= s_w(T_w + K_w/T_w) if T_w^2 <= K_w, and
|delta_w| >= 2 s_w sqrt(K_w) always. (|M_12| <= sum 3 s_a |lambda_a| = sum sqrt(9c_a u_a); t + K/t decreases on (0, sqrt K].)
Budget: sum_{n_w = 1} 36 c_w c_{a(w)}/u_{a(w)} + sum_{n_w >= 4} c_w F_w <= ||2 Pi_Y Pi_Z l||^2 (= Delta_AY, seven planes),
F_w = (T_w + K_w/T_w)^2 if T_w^2 <= K_w, else 4K_w. Events with n_w in {2, 3} cost nothing (delta = 0 is possible, S18).
Checks: check_deg1.py (exact formula for the 61 events with n_w >= 4 of the test realizations to 2.0e-15, |M_12| <= T_w
in all; no degree-one event occurs there), check_deg1_synth.py (the degree-one algebra on 10^4 random instances,
relative error 1.3e-12).
R1-TRINE (x = 10, nu_BC = 1/4, exact-trine sub-case). beta beta_C = 3a/4 and beta^2 + beta_C^2 <= 3/4 - 3a/2 (3.97(d)),
so a <= 1/4 and Delta_BC = 4 nu_B nu_C - 3a/2 = 9a^2/2 + 3a(beta^2 + beta_C^2) - 3a/2 lies in [9a^2 - 3a/2, 3a/4]
(upper end iff d = 19), so Delta_BC <= 3/16; theta_BC = 0, every pair of B has a common C-neighbour and vice versa (3.97(f)),
hence sum_c C(|N_B(c)|,2) >= 45 and sum_b C(|N_C(b)|,2) >= 45, i.e. sum_c max(0, C(|N_B(c)|,2) - 3) >= 15 (at least three
C-events with >= 4 B-neighbours, each with Delta_B(g_c) <= 0 by 3.97(h)), and the same for B; and 3.91(f) gives
sum_c c_c 6 xi_c/(6 - xi_c) <= 3a/4. Check: random (a, beta) on the Gram-feasible set (86625 samples): Delta_BC - 3a/4 <= 0,
Delta_BC >= 9a^2 - 3a/2, a <= 1/4.

### entry 8 (12:45 UTC) R1-AROW (PROVED, checked): the A-rows split by context
Rank-one seven-plane case of (10,10,x). For a in A, lambda_a = <l|g_a>, mu_a = <m|g_a> (lambda_a conj(mu_a) real, 3.78(e)):
 3c_a(1 - 3f_B(a)) =  (sqrt3/2) alpha lambda_a conj(mu_a) - Delta_AB u_a + u_a sum_{b in B - N_B(a)} |phi_b|^2,
 3c_a(1 - 3f_C(a)) = -(sqrt3/2) alpha lambda_a conj(mu_a) - Delta_AC u_a + u_a sum_{c in C - N_C(a)} |phi_c|^2,
with sum_a lambda_a conj(mu_a) = <l|m> = 0, sum_a |mu_a|^2 = 1. Proof: (RI) of 3.91(a) with Eg_a = lambda_a h, so
4|<g_y|Eg_a>|^2 = u_a |phi_y|^2; Delta_Y(g_a) = lambda_a conj(2<Pi_Y h|g_a>) - u_a 4||Pi_Y h||^2, and from Pi_B h =
(sqrt3/2) alpha y_N + (beta/2 - tau) b', Pi_C h = -(sqrt3/2) alpha z_N + beta w + P_{C1} l_perp/2 (proof of 3.97(c)),
<y_N|g_a> = mu_a/2 + (sqrt3/2) alpha lambda_a, <z_N|g_a> = mu_a/2 - (sqrt3/2) alpha lambda_a, <b'|g_a> = beta lambda_a,
<w|g_a> = -tau lambda_a, <P_{C1} l_perp|g_a> = (nu_C - 3a/4) lambda_a: 2<Pi_B h|g_a> = (sqrt3/2) alpha mu_a + nu_B lambda_a,
2<Pi_C h|g_a> = -(sqrt3/2) alpha mu_a + nu_C lambda_a, 4||Pi_B h||^2 = nu_B + Delta_AB, 4||Pi_C h||^2 = nu_C + Delta_AC.
The sum of the two rows is F4; summing over a gives 9 m_AB = 3 - nu_B + sum_{a~b} u_a |phi_b|^2.
Check: check_arow.py (48 synth_bc models, x = 10, 11, 12, d = 19 and wide; the per-vector identities for random g in S_A,
||h|| = 1/2, <l|h> = nu_B + nu_C - 1/2 (= 3.74(d)), 4||Pi_B h||^2 = gamma^2, Delta_AB = 3a/4 + 4 tau^2): max error 1.2e-14.

### entry 9 (12:47 UTC) R1-TRINE(b) (PROVED)
x = 10, nu_BC = 1/4. If |N_B(c)| in {3,4} for all c in C and |N_C(b)| <= 4 for all b in B, then exactly six C-events
have four B-neighbours and a > 4/27. Proof: every pair of B has a common C-neighbour (3.97(f)), so e = 0 in 3.91(g) with
(X, Y) = (B, C): k >= 6 and 9 Delta_BC > k - 5 >= 1. R1-TRINE gives Delta_BC <= 3a/4 <= 3/16, so k - 5 < 27/16, k <= 6,
and 3a/4 > 1/9. (Same with B and C exchanged under the exchanged hypothesis; 3.91(g) needs an event with 0 < u < 1,
true by positivity and Cor 3.2.)

==========================================================================================================================
## FINAL REPORT (r1seven, round 8; first written 12:47 UTC, updated below if needed)
Target: rank one (r = 1) with seven common trine planes on a 10-event context A of (10,10,x), x in {10,11,12}.
NOT EXCLUDED. New results (all for this case unless said otherwise; positivity assumed):
PROVED
 R1-DEG4/4' (any rank-one 10-event context, any number of planes): GF identity Lambda_{N_A(w)}(s_w, phi_w) = (3s_w, lambda_w);
   the defect delta_w = lambda_w - phi_w = -2<Pi_Z l|g_w> has sum_{w in Y}|delta_w|^2 = ||2 Pi_Y Pi_Z l||^2 (= Delta_AY with
   seven planes, = 0 under (T3)); n_w >= 4 => |delta_w|^2 >= 4c_w(n_w - 3 - U_w)(1 - U_w) (sharper: entry 7).
 R1-DEG1: a degree-one event w ~ a has |delta_w|^2 = 36 c_w c_a/u_a. Budget: degree-1 and degree->=4 events of Y cost
   at most Delta_AY in total; degrees 2, 3 are free.
 R1-TAIL(a)-(c): theta_AB, theta_AC < 3/4; min(theta_AB, theta_AC) <= sqrt5/4; min(theta_AB, theta_BC) < 2/5 (and
   min(theta_AC, theta_BC) < 2/5 for x = 10). [Lemma 3.98 gives 0.54 for the minimum of all three, computer-assisted.]
 R1-DD: at most 8 pairs of A lack a common neighbour in both B and C; sum_{y in B u C} C(|N_A(y)|,2) >= 37.
 R1-AROW: the A-row identities split by context, with the real numbers lambda_a conj(mu_a) (sum 0).
 R1-TRINE(a),(b): exact-trine sub-case nu_BC = 1/4 (x = 10): a <= 1/4, Delta_BC in [9a^2 - 3a/2, 3a/4]; all pairs of B
   and of C covered; under the {3,4} degree pattern exactly six degree-4 events and a > 4/27.
 R1-CONS: (1) no pair is sparse (3.90(b)); (2) (B,C) and at least one of (A,B), (A,C) contain an event with >= 4
   neighbours in the other context; (3) def > 0.5053 for (A,B) [both directions] or for (B,C) [(C,B) too if x = 10], with
   a D-independent I, |I| >= |N_D(I)| + 4, |N_D(I)| <= 3, |I| >= 5, each event of I sharing neighbours with >= 6 others;
   (4) x in {10,11}: if theta_AB >= 0.371 then some C-event has >= 4 B-neighbours (x = 10: also some B-event has >= 4
   C-neighbours); (5) in every pair (W,X), |W| = 10, some event shares X-neighbours with >= 4 others.
COMPUTER-ASSISTED (exact rational branch-and-bound, no floating point in the decisions)
 R1-TAIL(d): min(theta_AB, theta_BC) < 0.371 (8379 boxes); (e) nu_BC >= 0.777 => theta_AB < 1/3 (227 boxes), so for x = 10,
   all |N_B(c)| <= 3 => def(A,B), def(B,A) > 5/9; (f) x = 10: theta_AB + theta_AC + theta_BC < 1.26 (3775 boxes), so
   def(A,B) + def(A,C) + def(B,C) > 1.32 (3.99(c): 0.52).
NUMERICAL: sup min(theta_AB, theta_BC) in [0.3703, 0.371) (all three ~0.3707 at the optimum); sup of the sum for x = 10 is
 5/4 (degenerate corners); for x in {11,12} the sum reaches ~1.48 (a -> 0, C_1 of dimension >= 2); sup min(theta_AB,
 theta_AC) ~ 0.45.
REMAINING SUB-CASES (all open):
 | partition  | sub-case                         | extra necessary conditions now known                                   |
 | (10,10,10) | nu_BC != 1/4, d in {19, 20}      | R1-CONS(1)-(5), R1-DD, R1-DEG1/4 budgets, sum of def > 1.32;            |
 |            |                                  | all |N_B(c)| <= 3 => def(A,B), def(B,A) > 5/9 (and B <-> C)           |
 | (10,10,10) | nu_BC = 1/4 (exact trine)        | R1-TRINE: Delta_BC <= 3a/4 <= 3/16, a <= 1/4, full double covering of   |
 |            |                                  | B and C; {3,4}-pattern => six degree-4 events, a > 4/27                |
 | (10,10,11) | all                              | R1-TAIL(c),(d), R1-CONS(1)-(5), R1-DD, R1-DEG budgets                   |
 | (10,10,12) | all                              | as (10,10,11) without R1-CONS(4)                                       |
DEAD ENDS: see the StructuredOutput (budget + covering escapes through U ~ 1 / small-probability events; degrees 2, 3
cost nothing; tails alone cannot exclude; x >= 11 sum bound; K-system linear algebra; connectivity of Z_A, Z_B).
Files: NOTES.md, check_deg4.py, check_deg1.py, check_deg1_synth.py, check_dd.py, check_arow.py, tails_r1.py, tails_r1b.py,
tails_pairs.py, bb_tail_r1.py, bb_tail_r1c.py, bb_tail_sum.py, bb_tail_sum10.py.

### entry 10 (12:51 UTC) last checks, then return
* bb_tail_r1c.py: for nu_BC >= 7/12 (x = 12, 3.97(g)) theta_AB reaches ~0.3759 (fails at t = 3/8 near a = 0.1875,
  beta = 0.3677); for nu_BC >= 0.658 (x = 11) it reaches > 0.36: no analogue of R1-TAIL(e) for x = 11, 12 (DEAD END).
* Remark (PROVED, from 3.78(e)): on a doubly uncovered pair both D_B- and D_C-edge equations hold, so besides R1-DD
  also t_a + t_a' = -(nu_B - nu_C)/((sqrt3/2) alpha) with t = mu/lambda real; t is constant on each class of Z_A.
* The extra tail constraints nu_B <= beta (3.78(f)) and nu_C <= beta_C (x = 10) do not bind at the optimum of
  min(theta_AB, theta_BC) (nu_B = 0.229 <= 0.305, nu_C = 0.218 <= 0.285), so the tail route stops at ~0.3707.
Final report: entry 9 block above. Returned ~12:55 UTC (before the 13:33 deadline; nothing further was in reach).
