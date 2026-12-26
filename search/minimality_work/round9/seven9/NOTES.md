# seven9 NOTES — rank one with seven common trine planes, exact-trine sub-case first

START: 2026-12-25 19:34:25 UTC
DEADLINE: 2026-12-25 21:14:25 UTC (100 min working time)

## Log
- 19:34 started; reading CONTEXT2..9, exclusions/13, round8 r1seven.
- 19:52 read everything. Structural findings (to be checked numerically on synthetic exact-trine models):
  (S1) EXACT-TRINE E-FORMULA: x = 10, nu_BC = 1/4. With e = b' + c' (unit; <b'|c'> = -1/2 after rephasing, 3.97(d)),
       f = unit vector of W - (B' + C') (only if d = 20; d in {19,20} by 3.78(a)), on W = psi^perp:
         E = l l^* - e e^* - (3/2) f f^*.
       Proof: (B,C) has 9 blocks with cosine 1/2 (u_j, v_j); the third trine lines w_j = u_j - v_j span W_3 and
       P_{u}+P_{v}+P_{w} = 3/2 on each block plane, so Pi_B' + Pi_C' = (3/2)P_{B'+C'} - P_{W_3}; W_3 = V_8 + Ce with
       V_8 = span(7 A-lines of the T_k, m) and A' = V_8 + Cl; E = A' + B' + C' - 3/2 on W.
       d = 19: E = ll^* - ee^*, eigenvalues +-1/2, so u_x = ||P_L g_x||^2 for EVERY event, L = span(l, e).
  (S2) coordinates: l = alpha n_8 + t w_9 + sigma n_9 + phi f (n_j = (u_j+v_j)/sqrt3), t = beta_B + beta_C = <e|l>,
       t^2 = 3(alpha^2 + sigma^2), t^2 + (3/4)phi^2 = 3/4; beta_B = (t + sqrt3 sigma)/2, beta_C = (t - sqrt3 sigma)/2.
       d = 19: t = sqrt3/2, alpha^2 + sigma^2 = 1/4 (one-parameter family), h = El = (1/2) lhat, lhat ⊥ e.
  (S3) CS bound (from 3.110(a)): every a in A has |N_B(a)| + |N_C(a)| <= 10 (rows P_a of Y_BC live on C - Q_a and
       have Gram I/4 + (3/4)s_P s_P^T > 0).
  (S4) exact-trine row identity (any exact-trine pair (X,Z)): 3c_x(1 - 3f_Z(x)) = u_x/4 - 4 sum_{z in N_Z(x)}|<g_z|Eg_x>|^2,
       i.e. n_x = 3 + U_x + 9u_x(S_x - 1/4)/(1 - u_x), S_x := (4/u_x) sum_{z in N}|<g_z|Eg_x>|^2 in [0, U_x]
       (S_x <= U_x needs |2<g_z|Eg_x>| <= sqrt(u_x u_z): true here since Eg_z in span(l,e)).
       => degree >= 4 needs U_x >= (4+5u_x)/(4+32u_x); degree >= 5 needs u_x >= 4/31; degree <= 2 needs u_x >= 4/13.
  (S5) 3D model (d = 19): Y_x = (3s_x, P_L g_x) unit in C (+) L; edge overlaps <g_x|g_y> = Y_x^T G Y_y, G = 1/3 (+) 2E|_L
       (2E|_L a reflection); column systems M^B_{N_B(c)} G Y_c = diag(1, S/2) Y_c (S = reflection e -> -e).
- PAUSE: worked 19:34:25-19:56:48 (22.4 min). RESUMED 2026-12-26 06:38:54 UTC. New DEADLINE (working time): 07:56:30 UTC.
- 06:47 check_trine9.py (600 explicit real exact-trine seven-plane models, 300 with d = 19, 300 with d = 20): all of
  S1 (E = ll^T - ee^T [- 1.5 ff^T]; 4E^2 = P_L in d = 19), S2 (t = beta_B + beta_C, t^2 + 3phi^2/4 = 3/4,
  t^2 = 3(a + sigma^2), Delta_AB = 3a/4 + beta_C^2, Delta_AC = 3a/4 + beta_B^2, Delta_BC = 3a(t^2 - 1/2)), the NEW
  identity Delta_BC = det(P_L Pi_B P_L) = det(P_L Pi_C P_L) in d = 19 (tr = 1), theta_AB^2 = 13/64 + 3 sigma(1-sigma)/16,
  ||Pi_C g||^2 = 1/4 + 3|<psi|g>|^2/4 on S_B, P_L Pi_C g = (1/2) S P_L g, |<h|Eg>| <= 2||Eh|| ||Eg||: errors <= 9e-15.
  (A first test of 2<g|Pi_C E|g> = ||Pi_C g||^2 - 3c for RANDOM g failed (1.5): it is an event-level identity; the exact
  version has + 2<g|Pi_C Pi_A|g>, which vanishes for events by triangle-freeness; checked to 7e-16.)
  KEY NEW CONSEQUENCES (d = 19): Delta_BC = det Omega_B = sum_{b<b'} (d_b ^ d_b')^2 <= sum_{b<b'} u_b u_b' (Cauchy-Binet,
  d_b = P_L g_b, |d_b|^2 = u_b); exact-trine row identity per event x with 0 <= eps_x <= u_x U_x:
     (1-u_x)(n_x - 3 - U_x) = 9 eps_x - 9u_x/4,  sum_x (1-u_x)(n_x - 3 - U_x) = 9(eps_tot - 1/4) <= 9 Delta_BC.
  => degree-3 events have U_x <= (9/4)u_x/(1-u_x); degree-4 events have U_x >= (4+5u_x)/(4+32u_x).
  Plan: light/heavy dichotomy + budget 9 Delta_BC <= 9 sum_{b<b'} u_b u_b' to exclude the exact-trine d = 19 case.
- 06:51 PROVED (d = 19, exact trine; checks pending on synthetic data):
  S9-TYPES: per event x of B u C (w.r.t. the other of B, C), t_x := (1-u_x)(n_x - 3 - U_x) = 9eps_x - 9u_x/4,
    0 <= eps_x <= u_x U_x. Hence n_x <= 4 + 27u_x/(4(1-u_x)) (n >= 5 => u >= 4/31), n_x <= 2 => u_x >= 4/13,
    n_x = 3 => 9u/(4(1+8u)) <= U_x <= 9u/(4(1-u)), n_x = 4 => U_x >= (4+5u)/(4+32u).
  S9-LIGHT: u_x < 16/295 => n_x = 4 (a light degree-3 b would need three degree-4 C-neighbours partitioning B - b, whose
    U's sum to 1 + 2u_b < 3(4+5eta)/(4+32eta), eta = 9u_b/(4(1-u_b)) < 4/31).
  S9-BUDGET: sum_{c in C} t_c = sum_{b in B} t_b = 9(eps_tot - 1/4) <= 9 Delta_BC <= 9 min(Q_B, Q_C), Q_X = sum_{x<x'} u_x u_x'
    (Cauchy-Binet on Delta_BC = det Omega_X); Q_X <= delta_X := 1 - max_X u (Q <= delta - delta^2/2).
  S9-HUB: delta_B <= 1/64 is impossible (and same for C), i.e. every B- and C-event has u < 63/64:
    step 1: light b's (all b != b*) have U_b >= 1 - kappa(delta_B), kappa(u) = 27u/(4+32u) < 1/10 <= u_{c*}, so c* ~ every b != b*,
    n_{c*} >= 9, t_{c*} >= 5 delta_C; budget: 5 delta_C <= 9 delta_B + (9/4) delta_C => delta_C <= (36/11) delta_B <= 0.0512;
    step 3: all c != c* light, degree 4, contain b*; sum_{c != c*}(1 - U_c) = 6 delta_B; C-budget 5 delta_C + 6(1-delta_C)delta_B
    <= 9 delta_B - 4.5 delta_B^2, B-budget symmetric; adding: 2(delta_B + delta_C) <= 3 delta_B delta_C, impossible for
    0 < delta <= 1 (delta > 0 by positivity).
