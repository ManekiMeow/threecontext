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
- 07:00 NEW (d = 19 AND d = 20): f is orthogonal to S_B and S_C (f in W - (B'+C')), so for g in S_B u S_C, Eg = E'g with
  E' = ll^* - ee^*, E'^2 = (1-t^2) P_{L2}, 1 - t^2 = 1/4 + 3phi^2/4 >= 1/4, L2 = span(l,e). Hence for b in B, c in C:
  4|<g_b|Eg_c>|^2 <= u_b u_c/(4(1-t^2)) <= u_b u_c, so eps_x <= u_x U_x and the type lemmas (S9-TYPES, S9-LIGHT) hold in
  d = 20 too.
  S9-DEG3: a degree-3 event b whose three neighbours all have degree <= 4 has u_b > 1/5 (covering at b => the three
  neighbours have degree 4 and partition B - b, sum of their U = 1 + 2u_b; each U_c >= g(u_c), g(u) = (4+5u)/(4+32u)
  convex decreasing, sum u_c = U_b <= 9u_b/(4(1-u_b)) => sum U_c >= 3 g(3u_b/(4(1-u_b))) > 1 + 2u_b for u_b <= 1/5).
  S9-34 (THEOREM): the {3,4}-pattern (all B- and C-degrees in {3,4}) is impossible in the exact-trine sub-case (d = 19, 20):
  k = 6 (3.91(g) + budget), exact budget 1 + M3_B + M3_C + W = sum_c t_c <= 9 Delta_BC <= 27/16, but the 4 + 4 degree-3
  events have u > 1/5 each: 1 + 8/5 > 27/16.
  KEY general identity: sum_c p_c (1 - U_c) + sum_b u_b r_b = 6 (p = 1-u, r_b = n_b - 3 - U_b), so
  sum_c p_c (4 - n_c) + sum_b u_b r_b = 6 - sum_c p_c r_c >= 6 - 9 Delta_BC >= 69/16.
- 07:00 check_types9.py: type-bound algebra (2e5 random instances, 0 violations); DEG3 threshold: 3g(3u/(4(1-u))) - (1+2u)
  decreasing, = 13/160 > 0 at u = 1/5 (exact); light lemma endpoint 3g(4/31) = 12/7; hub constants exact
  (kappa(1/64) = 3/32 < 1/10, delta_C <= 9/176 < 16/295, g(9/176) = 749/992); d = 20: 4<g|Eh>^2 <= u(g)u(h) on 4000 random
  pairs (max -1.9e-8), <f|g> = 0 on S_B, S_C. check_budget9.py (600 models): tr(Pi_A Pi_B Pi_C) = 0, 2tr(Pi_B Pi_C E) = 1/4,
  4tr(Pi_B E Pi_C E) = 1/4 + Delta_BC (errors <= 7e-15); Delta_BC <= 3/16, a <= 1/4.
  THEOREM S9-B4 (d = 19 and 20): some B-event has >= 5 C-neighbours and some C-event has >= 5 B-neighbours.
  Proof: exact budget  sum_c t_c = 5 + sum_c p_c e_c - sum_b u_b e_b + W <= 9 Delta_BC <= 27/16  (e = n - 4), i.e.
     sum_b u_b e_b - sum_c p_c e_c >= 53/16 + W.                                                      (*1)
  If every b has n_b <= 4: sum_b u_b e_b <= 0, so sum_c p_c (4 - n_c) >= 53/16. Covering at c forces n_c >= 3
  (sum_{b in N(c)} (n_b - 1) >= 9 with n_b <= 4); a degree-3 c has u_c > 1/5 (S9-DEG3), so there are at most 4 and
  sum_c p_c(4 - n_c) <= sum_{deg 3} p_c < 4 * 4/5 = 16/5 < 53/16. Contradiction. Symmetric for C.  (S9-34 is a corollary.)
- 07:02 check_d20q.py (400 d = 20 models): with rho^2 = 1 - t^2 (>= 1/4), L2 = span(l,e), Omega'_B = P_L2 Pi_B P_L2:
  4 rho^2 tr Omega'_B = 1 and 16 rho^4 det Omega'_B = 3a rho^2 (ratio 1 to 4e-14; proof: in the ONB (e, (l-te)/rho),
  Omega'_B = [[1/4, sqrt3 sigma/(4rho)], [., t^2/(4rho^2)]] using nu_B = t beta_B, so det = (t^2 - 3sigma^2)/(16rho^2) = 3a/(16rho^2)).
  Since Delta_BC = 3a(1/2 - rho^2) <= 3a rho^2: Delta_BC <= sum_{b<b'} u_b u_b' sin^2(angle(d_b,d_b')) <= Q_B in d = 20 too
  (|P_L2 g_b|^2 = u_b/(4rho^2)), equality structure in d = 19. Hence S9-HUB holds for d = 19 and d = 20.
  Explored (not closed): the single global inequality sum_{x in B u C} (2u_x - 1)(n_x - 4) >= 10 - 18 Delta_BC + 2W
  (>= 53/8 + 2W) together with covering and the type lemmas; configurations with high-degree events on both sides survive
  the coarse bounds (e.g. one degree-6 event of u ~ 0.3 per side plus ~6 degree-3 events adjacent to it is borderline:
  needs u-mass ~ 1.01), so finishing needs a finer (LP-type, non-enumerative) argument.

==========================================================================================================================
## FINAL REPORT (seven9, round 9; written 07:08 UTC, working time ~ 75 min of 100)
Setting: (10,10,10), A rank one with seven common trine planes, exact-trine sub-case nu_BC = 1/4 (Theta_BC = 0),
d in {19, 20} (3.78(a)); positivity. NOT fully excluded. New results (PROVED unless said otherwise):
 S9-EFORM  E = ll^* - ee^* - (3/2)ff^* on psi-perp (e = b' + c', f = unit vector of W - (B'+C'), only for d = 20);
           f is orthogonal to S_B and S_C; d = 19: 4E^2 = P_L, u_x = ||P_L g_x||^2 for every event, L = span(l, e).
 S9-TAIL   l = alpha n_8 + t e + sigma n_9 + phi f, t = beta_B + beta_C, t^2 = 3(a + sigma^2), t^2 + 3phi^2/4 = 3/4,
           nu_B = t beta_B, nu_C = t beta_C, Delta_AB = 3a/4 + beta_C^2, Delta_AC = 3a/4 + beta_B^2, Delta_BC = 3a(t^2 - 1/2);
           d = 19: theta_AB^2 = 13/64 + 3sigma(1-sigma)/16 in (1/16, 1/4) (same for AC with -sigma), so def(A,B), def(A,C) > 1/3.
 S9-DET    rho^2 := 1 - t^2 >= 1/4: 16 rho^4 det(P_L2 Pi_B P_L2) = 16 rho^4 det(P_L2 Pi_C P_L2) = 3a rho^2 >= Delta_BC
           (= in d = 19); hence Delta_BC <= Q_X = sum_{x<x' in X} u_x u_x' <= delta_X - delta_X^2/2 (X = B, C).
 S9-CS10   (any exact-trine pair (X,Y) of 10-event contexts, Z third) |N_X(z)| + |N_Y(z)| <= 10 for every z in Z.
 S9-ROW    t_x := (1-u_x)(n_x - 3 - U_x) = 9eps_x - 9u_x/4, 0 <= eps_x <= u_x U_x (x in B u C, both d);
           sum_C t_c = sum_B t_b = 9 eps_tot - 9/4 <= 9 Delta_BC <= 27/16.
 S9-TYPES  n >= 5 => u >= 4/31; n <= 2 => u >= 4/13; n = 3 => 9u/(4(1+8u)) <= U <= 9u/(4(1-u)); n = 4 => U >= (4+5u)/(4+32u).
 S9-LIGHT  u_x < 16/295 => n_x = 4.
 S9-DEG3   a degree-3 event whose three neighbours have degree <= 4 has u > 1/5.
 S9-B4     THEOREM: some B-event has >= 5 C-neighbours and some C-event has >= 5 B-neighbours.
 S9-34     Corollary: the {3,4}-pattern (left open by R1-TRINE(b)) is impossible.
 S9-HUB    every event of B u C has u < 63/64 (both d).
Checks: check_trine9.py, check_types9.py, check_budget9.py, check_d20q.py (all pass, errors <= 1e-14; exact rationals for
the thresholds).
REMAINING (exact-trine sub-case): both B and C contain events of degree >= 5 (u >= 4/31); max u < 63/64; light events
(u < 16/295) have degree 4 and U >= (4+5u)/(4+32u); degree-3 events have u > 1/5 unless adjacent to a degree->=5 event;
degree-<=2 events are adjacent to a degree->=6 event and have u >= 4/13; global inequality
sum_{x in B u C} (2u_x - 1)(n_x - 4) >= 10 - 18 Delta_BC + 2W >= 53/8 + 2W.
Rest of rank one / seven planes: x = 10 with nu_BC != 1/4, x = 11, 12: unchanged from round 8 (open).
- 07:14 addenda for the report: (i) Delta_BC = 4 nu_B nu_C - 3a/2 re-derived from S9-EFORM (f perp S_B, S_C so
  tr(Pi_B E Pi_C E) = tr(Pi_B E' Pi_C E') = nu_B nu_C - beta_B beta_C/2 + 1/16, and 2tr(Pi_B Pi_C E) = 1/4 from
  tr(Pi_A Pi_B Pi_C) = 0), so no unverified input is used; (ii) S9-SCORE exact identity
  sum_{x in B u C} (2u_x - 1)(n_x - 4) = 29/2 + 2W - 18 eps_tot  (>= 10 + 2W - 18 Delta_BC >= 53/8 + 2W).
  Borderline example (guidance only): per side 5 degree-3 events (u ~ 0.06, adjacent to a degree-5 event of u ~ 0.13),
  4 degree-4 events; score ~ 7.3 vs 53/8 + 2W ~ 7.57: the coarse inequalities nearly allow it, so the open part needs the
  per-event U-constraints (sum_c U_c = sum_b u_b n_b with U_c >= ((1-u)(n-3) + 9u/4)/(1+8u)) used jointly.
  Returning StructuredOutput now.
- 07:16 S9-SCORE(b) (PROVED, from (*1) and W = sum_b u_b U_b >= sum_b u_b gamma+(n_b,u_b), gamma(n,u) = ((1-u)(n-3) + 9u/4)/(1+8u)):
     sum_{c: n_c<=3} p_c (4-n_c) + sum_{b: n_b>=5} u_b (n_b - 4 - gamma(n_b,u_b))
        >= 53/16 + sum_{c: n_c>=5} p_c (n_c - 4) + sum_{b: n_b=4} u_b g(u_b) + sum_{b: n_b<=3} u_b (4 - n_b + gamma+(n_b,u_b)).
  Low-degree C-events not adjacent to a degree->=5 B-event are degree-3 with u > 1/5 (covering + S9-DEG3).
  Working time used: 22.4 min (Dec 25) + ~38 min (Dec 26) ~ 61 min. Final StructuredOutput being returned (07:17).
