# d19e NOTES

Start: 2026-12-25 19:34:25 UTC
Deadline (100 min working time): 2026-12-25 21:14:25 UTC

## Log

- 19:34 started; reading CONTEXT2-9 and exclusions/13.
- 19:50 read everything (CONTEXT2-9, 13 statements 3.53, 3.68, 3.73-3.76, 3.79-3.80, 3.83, 3.92-3.94, 3.100,
  3.105, 3.110, 3.114-3.116, Section 9; round8 d19c NOTES + VERDICTS; round4 dim19 entries 9-12).
  Orientation (no claims yet):
  * Degree one N_B(a) = {b} is a perturbation (Frobenius size sqrt(2c_a/(1-c_a))) of the rank-one / 7-8 trine-plane
    configuration with tail line l ~ w_a/|w_a|, nu_B ~ rho small; first-order counts balance (d19c).
  * Perturbative covering ("36 pairs of A-a need >= 12 heavy triangles, B has 10 events") only works when the
    pair-mass error O(sqrt U) << 1/12; at c_a >= 1/326 the crude constants allow light 4-events of mass ~4U_y.
  * Aligned argument 3.80(f) (uniform identity (L) for all events + contraction mu_j < 1) is the model of an exact
    degree-one exclusion; in general d = 19 the per-event identity of Thm 3.53 holds only for third-context events.

## Resumed session 2

- Resumed 2026-12-26 06:37:32 UTC. Previous session used ~15 min working time (19:34-19:50 on 12-25).
  Remaining working time ~85 min. NEW DEADLINE: 2026-12-26 08:02 UTC.
- 06:38 re-reading context (memory of session 1 not available).
- 06:52 re-read CONTEXT2-9, 13: 3.83, 3.92-3.94, 3.100, 3.114-3.116, round8 d19c NOTES. Now reading 3.105, 3.110.
- 06:58 (clock check: only ~20 min elapsed since resume). Orientation notes (no claims yet):
  * Exact consequences of degree one checked by hand: (Theta_AB)_aa = rho - 1/4 - 3c_a/4; Gram of r_x = (1-Pi_B)g_x is
    (3/4)(I - ss^T) - Theta_AB (eigenvalues 1 - kappa_j^2); for x in A - a with no common C-neighbour of a and x:
    <Eg_a|v_x> = (s_a/s_b)<g_b|g_x> - s_a s_x(3/2 - e_a/(1-c_a)) (small), where v_x = P_U' g_x.
  * ||P_U' g_b||^2 ~ 2c_b (not small): the degree-one configuration is NOT event-level close to the exact eight-plane
    model (B'w^_a = (s_a/s_b)w_b/sqrt(1-c_a) is a small vector, so its direction is unstable). Stable-3.110 for (B,C)
    needs the ninth (B',C') direction f, which is not ~ w^_b.

## entry 1 (07:01): refined DEG1-NB; |N_A(b)| <= 6 (PROVED, hand proof)
Setting: d = 19, N_B(a) = {b}, n = |N_A(b)|, k = n - 1, M = N_A(b) - a, m = m(M), q = c_a/c_b, mu = m/(1-c_a),
R = 2mu/(1-mu). Inputs: Prop 3.116(e) (column identity at b with the bound rho_1 = 2 s_b sqrt(m - m^2/(1-c_a))
sqrt(2c_a(1-c_b)/(1-c_a))), Prop 3.83(b) (q <= (1-9c_b)/(1-3c_b)^2 <= 1 - 3c_b), and the trivial refinement
  m(M) >= k/9 - c_a   (sum over A - a of (1/9 - c_x) equals c_a, every term >= 0; DEG1-NB used k(1/9 - c_a)).
Reduction: -lambda = c_b(3mu - 1) + c_a(1 - mu), rho_1 = 2c_b sqrt(2q(1-c_b)mu(1-mu)); for mu in [1/3, 1) the
inequality |lambda| <= rho_1 is the quadratic x^2 - 2 sqrt((1-c_b)R) x + (R - 1) <= 0 in x = sqrt(q), so it needs
1 - c_b R >= 0 and sqrt(q) >= L(R) := sqrt((1-c_b)R) - sqrt(1 - c_b R), L increasing in R.
* k >= 7: R >= 2(7/9 - 1/25)/(2/9) = 6.64, L >= sqrt(6.64*8/9) - 1 > 1.4 > sqrt(q). k = 9: mu = 1, rho_1 = 0 < 2c_b.
* k = 6: R >= 4 - 6c_a > 4 - 6c_b, L(4 - 6c_b) > 1 - 1.5c_b >= sqrt(1 - 3c_b) >= sqrt(q) (elementary, c_b <= 1/9).
=> n = |N_A(b)| <= 6. Guidance scan scan_nb.py / scan_nb2.py (adds the second bound
|<P_U'psi_M|Eg_b>| <= ||P_U'psi_M|| (1/2) sqrt(1 - 9c_b - q(1-3c_b)^2/(1-c_a)) and the gamma_b, d_b bounds of 3.94
step 3): n >= 7 infeasible; n = 6 needs q >= 0.336, c_a <= 0.0263, c_b <= 0.0674; n = 5: q >= 0.0718; n = 4: no new
constraint; n = 3: q >= 0.061; n = 2: q >= 0.251, c_b <= 0.0775 (numerical, grid).

## entry 2 (07:13): checks of entry 1 + closed-form thresholds n = 2, 5, 6 (PROVED)
check_nb.py (log check_nb.log): on all 5566 directed edges a~b (any contexts) of the 21 rlz.py realizations
(base + extra/blow-ups/degenerate + splits): 3.116(e) general identity err 3.0e-15; ||P_U'Eg_b||^2 =
||Pi_A E g_b||^2 - |<Eg_a|g_b>|^2/(1-c_a) err 2e-16 (and <= u_b/4 - |<Eg_a|g_b>|^2/(1-c_a) always);
||P_U'psi_M||^2 = m - m^2/(1-c_a) err 1.7e-15; min-bound for |<EP_U'psi_M|g_b>| holds (min slack -5e-16, rounding).
Closed forms (consts_nb.py, consts_nb.log). From -lambda <= rho_1 resp. lambda <= rho_1 (entry 1 notation):
  s := sqrt(q) >= L(R) = sqrt((1-c_b)R) - sqrt(1-c_bR) (L incr. in R; for R >= 1 incr. in c_b, so L >= sqrt(R)-1),
  s >= L'(R) = sqrt(1-c_bR) - sqrt((1-c_b)R) (L' decr. in R; for R <= 1 incr. in c_b, so L' >= 1 - sqrt(R)).
  m in [k/9 - c_a, k/9], c_a = q c_b <= q/9:
  n=6 (k=5): R >= 2(5/9-c_a)/(4/9) = 2.5 - 4.5c_a >= 2.5 - s^2/2  =>  (1+s)^2 >= 2.5 - s^2/2  <=>  3s^2+4s-3 >= 0
             => s >= (sqrt13 - 2)/3, q >= 0.28642.
  n=5 (k=4): R >= 1.6 - 3.6c_a >= 1.6 - 0.4 s^2  =>  7s^2+10s-3 >= 0  =>  q >= ((sqrt46-5)/7)^2 = 0.06483.
  n=2 (k=1): R <= 2/(8-9c_a) <= 2/(8-s^2) => s >= 1 - sqrt(2/(8-s^2)) => q >= 0.24231 (3.116(f) had 0.2354).
  n=3: closed form gives only 0.05804; keep 3.116(f): q > 0.05822.  n=7 rigorous step of entry 1:
  sqrt(4-10c+6c^2) >= 2 - 2.5c - c^2/8 (square: needs 0.625c + c^2/64 <= 0.25), sqrt(1-4c+6c^2) <= (1-c)^2 + 3c^3
  (square: needs 2 - 11c + 6c^2 + 9c^3 >= 0), so L(4-6c) >= 1 - c/2 - 9c^2/8 - 3c^3 > 1 - 3c/2 >= sqrt(1-3c) >= sqrt(q)
  (c = c_b <= 1/9). [07:20 correction: an earlier line here used sqrt(1-4c+6c^2) <= (1-c)^2, which is FALSE
  for small c; entry 1's k = 6 sentence is to be read with this corrected chain.]
  n=1 (N_A(b) = {a}): lambda = c_b - c_a, rho_1 = 0, so c_a = c_b, |<g_a|g_b>| = 1, g_a = g_b in S_A cap S_B = C psi:
  impossible. Numerical scans (grid, guidance only): n=6 q >= 0.336, n=5 q >= 0.0718, n=2 c_b <= 0.0776.

## entry 3 (07:14): HS-budget identity (PROVED, general) and degree-one mass concentration (PROVED)
Notation: any a in context X (|X| = 10, 0 < c_a), Y another context, Z the third; U' = X' cap w_a^perp (dim 8);
for y in Y: M_y = N_X(y) - a, m_y = m(M_y), mu_y = m_y/(1-c_a), 1_y = [a ~ y], beta_y = <g_a|g_y>/2 + <g_a|Pi_Z|g_y>.
D19E-HSID:  <P_U' psi_{M_y} | E g_y> = (1/2) s_y (1 - 3mu_y) - s_a (1_y - mu_y) beta_y.
Proof. S_X = C psi + C w^_a + U' (orthogonal); <psi|psi_M> = m, <w_a|psi_M> = -s_a m (a not in M), so
P_U'psi_M = psi_M - m psi + (s_a m/(1-c_a)) w_a and ||P_U'psi_M||^2 = (1-c_a)mu(1-mu). E psi = 0. For x in X, y in Y:
<g_x|E|g_y> = <g_x|g_y>/2 + <g_x|Pi_Z|g_y> - (3/2)s_x s_y, and <g_x|Pi_Z|g_y> = 0 when x ~ y (triangle-free); also
sum_{x in M_y} s_x <g_x|g_y> = s_y - s_a<g_a|g_y> (psi = sum_X s_x g_x). Hence <psi_M|Eg_y> = (s_y - s_a<g_a|g_y>)/2
- (3/2) m s_y, <w_a|Eg_y> = <g_a|Eg_y> = beta_y - (3/2)s_a s_y, and m + c_a mu = mu gives the formula (case 1_y = 1:
<g_a|Pi_Z|g_y> = 0; case 1_y = 0: <g_a|g_y> = 0).  []
D19E-HSB:  sum_{y in Y} |<P_U'psi_{M_y}|Eg_y>|^2 / ((1-c_a) mu_y(1-mu_y)) <= tr(P_U' E Pi_Y E P_U') <= tau_a :=
tr(P_U'E^2) = (1/4) sum_{x != a} u_x - c_a u_a/(4(1-c_a)) = 2c_a/(1-c_a) (last step: sum_X u = 1, |X| = 10);
terms with mu_y in {0,1} have P_U'psi_{M_y} = 0, so their numerator vanishes (and they are dropped).
Proof: Cauchy-Schwarz per y; sum_y |g_y><g_y| = Pi_Y <= 1; tr(P_U'E^2) = sum_X ||Eg_x||^2 - ||Ew_a||^2/(1-c_a). []
For y = b in degree one this is 3.116(e) (numerator lambda/(2 s_b)); the new content is that ALL y share one budget.
D19E-C0 (degree one N_B(a) = {b}, Y = C, Z = B): Pi_B g_a = (s_a/s_b) g_b, so beta_z = 0 for z in
C_0 := C - (N_C(a) u N_C(b)); hence, with phi(mu) = (1-3mu)^2/(4mu(1-mu)) and k_z = |N_A(z) - a|:
   sum_{z in C_0} c_z phi(mu_z) + (nonneg. terms of N_C(a) u N_C(b)) <= 2c_a,  1 <= k_z <= 8 on C_0
(k_z = 0 or 9 would force s_z = 0). phi decreases on (0,1/3), increases on (1/3,1); m(M_z) in [k_z/9 - c_a, k_z/9]
gives for k_z != 3 (c_a <= 1/25): phi(mu_z) >= min(phi(50/216), phi(91/216)) = phi(91/216) = 3249/45500, so
   m({z in C_0 : k_z != 3}) <= (91000/3249) c_a < 28.01 c_a      (-> 17.8 c_a as c_a -> 0).
Same for B_0 := {y in B - b : N_C(y) cap N_C(a) = empty} (beta_y = <g_a|Pi_C|g_y> = 0), sharing the budget with b.
Checks: check_hs.py (log): identity on 19784 (a,y) instances, 1592 (X,a,Y) cases, 21 realizations, err 1.6e-15;
||P_U'psi_M||^2 and tau formulas err < 7e-15; both inequalities hold (min slack -6e-16), max budget use 0.60.
check_c0g.py: general form "beta_z = 0 => exact numerator" (z !~ a, N_Y(z) cap N_Y(a) empty), 8 instances, err 6e-16.
check_c0.py: no degree-one pair exists in the test realizations (0 cases), so D19E-C0 itself is pure algebra on HSID.

## entry 4 (07:17): attempts on the open n = 4 / q <= 0.045 regime (DEAD ENDS, guidance only)
* HSB at y = b for n = 4: |lambda| ~ (2/3)c_a, b-term ~ q c_a/2 <= 0.023 c_a of the budget 2c_a: no constraint.
* HSB + D19C-DEG1COVER (36 pairs of A - a covered in B and in C, c_a <= 1/200): b covers 3 pairs, nine k=3
  events cover 27, so >= 6 extra pairs need events with k_y >= 4. HSB caps the mass of such events in B_0 / C_0 by
  18.7 c_a (c_a <= 1/200), but outside B_0 the term s_a mu_y beta_y can hide events with c_y <~ 7 c_a |beta_y|^2
  (sum |beta_y|^2 <= ||Pi_C g_a||^2 <= 1). Heuristic total k != 3 mass in B - b <~ 49 c_a (<= 0.245): two light
  4-events (c_y > 1/326 each) fit. No contradiction from counting + budget alone.
* Exactness relation for x in A - a: f_B(x) = 1/3 - (2/(3 s_x)) <psi_{N_B(x)}|E g_x>, |f_B(x) - 1/3| <= 1.41 sqrt(delta_x)
  (delta_x = 1/9 - c_x, sum delta_x = c_a): sum_x |f_B(x) - 1/3| <= 4.24 sqrt(c_a) ~ 0.3 at c_a = 1/200, larger than the
  light-event excess sum_y c_y (k_y - 3). First-order mass counting cannot see the light 4-events (as in round 8).
* sum of the B- and C-budgets: tr(P_U' E (Pi_B + Pi_C) E P_U') <= 3 tau - ||Pi_A E P_U'||_HS^2: no better than 2 tau.

## FINAL REPORT (written 07:22 UTC, session 2; deadline 08:02)
Status: dimension 19 NOT excluded; degree one NOT excluded completely. New: |N_A(b)| <= 6, new thresholds for
n = 2, 5, 6, and a global "HS budget" for every small event (D19E-HSB) with a mass-concentration corollary.
Claims (all in d = 19, contexts (10,10,10), S_X cap S_Y = C psi; degree one = N_B(a) = {b}; n = |N_A(b)|,
k = n-1, M = N_A(b) - a, m = m(M), mu = m/(1-c_a), q = c_a/c_b; inputs 3.83(b), 3.116(e),(f), Lemma 1.1):
 D19E-MRANGE   PROVED  m(M) in [k/9 - c_a, min(k/9, 1-c_a)]  (sum_{A-a}(1/9 - c_x) = c_a, all terms >= 0).
 D19E-B2       PROVED  ||P_U'Eg_b||^2 <= (1/4)(1 - 9c_b - q(1-3c_b)^2/(1-c_a)), hence
               |c_b - c_a - m K_ab| <= 2 s_b sqrt(m - m^2/(1-c_a)) min{sqrt(2c_a(1-c_b)/(1-c_a)), (1/2)sqrt(...)}.
 D19E-NB7      PROVED  n <= 6 (and n != 1).  (entry 1, corrected chain in entry 2)
 D19E-NBTHR    PROVED  n = 2 => q >= 0.24231;  n = 5 => q >= 0.06483;  n = 6 => q >= 0.28642 (entry 2).
 D19E-HSID     PROVED  identity of entry 3 (any a, any Y), checked on 19784 instances.
 D19E-HSB      PROVED  sum_y |<P_U'psi_{M_y}|Eg_y>|^2/((1-c_a)mu_y(1-mu_y)) <= tr(P_U'E^2) = 2c_a/(1-c_a).
 D19E-C0       PROVED  degree one: sum_{z in C_0} c_z (1-3mu_z)^2/(4mu_z(1-mu_z)) <= 2c_a, C_0 = C - N_C(a) - N_C(b);
               mass of {z in C_0: |N_A(z) - a| != 3} < 28.01 c_a (18.7 c_a if c_a <= 1/200); same for B_0.
 D19E-SCAN     NUMERICAL (grid) n = 5: q >= 0.0718; n = 6: q >= 0.336, c_a <= 0.0263, c_b <= 0.0674;
               n = 2: c_b <= 0.0776; n = 4: c_a <= 0.037; n >= 7 empty (consistent with D19E-NB7).
Remaining degree-one sub-cases (c_a in (1/326, 1/25], q in (9/326, 1-3c_b]):
   n = 1      excluded (pair intersection)          n = 4  OPEN: no constraint from the column identity;
   n = 2      q >= 0.2423 (num.: c_b <= 0.0776)            contains the whole regime q <= 0.045 (idea (1))
   n = 3      q > 0.05822 (3.116(f))                n = 5  q >= 0.0648 (num. 0.0718)
   n = 6      q >= 0.2864 (num. q >= 0.336, c_a <= 0.0263)   n >= 7 excluded
 In every open case D19E-C0 holds (most C_0- and B_0-mass on events with exactly 3 neighbours in A - a).
Dead ends: see entry 4 and the orientation notes (event-level eight-plane picture false: ||P_U'g_b||^2 ~ 2c_b;
first-order covering vs light 4-events; 3.94 refinement only |tr(P_U'E)| <= 4 sqrt(c_a/(1-c_a)); stable 3.110 needs
the ninth (B,C) direction; Xi zero blocks need graph data; sum_x s_x<g_a|g_x> = 0 balanced at O(s_a)).
Files: NOTES.md, scan_nb.py, scan_nb2.py (guidance), check_nb.py/.log, check_hs.py/.log, check_c0.py/.log,
check_c0g.py/.log, consts_nb.py/.log.

## addendum to FINAL REPORT (07:24)
consts_c0.py (exact rationals, log consts_c0.log): K(c_a) = 2/min(phi(mu_2), phi(mu_4)) in D19E-C0 equals
91000/3249 = 28.009 at c_a = 1/25, 21.92 at 1/50, 19.67 at 1/100, 18.68 at 1/200, 18.32 at 1/326, 17.78 at 0
(K increases with c_a, so the bound mass(k_z != 3 in C_0) <= K(c_a) c_a holds with K(1/25) on the whole range).
Further first-order covering attempt (n = 4, c_a <= 1/200, C-side): N_C(b)-events only cover pairs inside
A_6 = A - N_A(b); the 21 pairs meeting M need >= 7 events of N_C(a) u C_0 of type (k = 3, >= 2 neighbours in M)
or light k >= 4 events; mass-weighted sum_z c_z |N_A(z) cap M| ~ 1 (f_C(x) ~ 1/3 on A - a) is compatible
(heavy events in N_C(b)). DEAD END at first order, like the B-side. (07:21) Continued after this addendum: entry 5 adds D19E-XB; see FINAL REPORT (updated) at the end.

## entry 5 (07:24): companion budget without beta-corrections, D19E-XB (PROVED)
For any a in X (|X| = 10), any other context Y, M_y = N_X(y) - a, m_y = m(M_y):
  <psi_{M_y}|E g_y> = (1/2) s_y (1 - 3m_y) - (1/2) s_a <g_a|g_y>        (same computation as D19E-HSID, no P_U')
  sum_{y in Y} |<psi_{M_y}|Eg_y>|^2 / m_y <= sum_{x in X-a} ||Pi_{N_Y(x)} E g_x||^2 <= (1/4) sum_{x in X-a} u_x = (9/4) c_a
(Cauchy-Schwarz: <psi_M|Eg_y> = sum_{x in M} s_x <Eg_x|g_y>, sum_{x in M} c_x = m; each pair (x,y), x ~ y, counted once).
Degree one: the correction vanishes for EVERY y in B - b and every z in C - N_C(a) (<g_a|g_y> = 0), so
  sum_{y in B-b} c_y (1-3m_y)^2/(4m_y) + (c_b(1-3m) - c_a)^2/(4 c_b m) <= (9/4) c_a,
  m({y in B - b : k_y != 3}) <= K'(c_a) c_a, K' = (9/4)/min(1/8, (1/3-3c_a)^2/(16/9-4c_a)):
  K'(1/25) = 80.0, K'(1/200) = 39.0, K'(1/326) = 37.8, K'(0) = 36 (consts_xb.log); same for C - N_C(a).
(This is the summed form of the round-8 per-event "4-events have c_y <~ 36 c_a" estimate; HSB is sharper on B_0, C_0.)
check_xb.py (log): identity on 19850 instances, err 2.1e-15; both inequalities hold (slacks >= -1.4e-15), equality
is attained in some realization cases (max ratio 1.0000), so the inequality chain is sharp as stated.

## FINAL REPORT (updated 07:24 UTC; supersedes the list above)
Dimension 19 NOT excluded; cross degree one NOT excluded completely.
PROVED: D19E-MRANGE, D19E-B2, D19E-NB7 (n = |N_A(b)| <= 6, n != 1), D19E-NBTHR (n=2: q >= 0.24231; n=5: q >= 0.06483;
n=6: q >= 0.28642), D19E-HSID + D19E-HSB (budget 2c_a/(1-c_a) shared by all y in Y, any small event a),
D19E-C0 (degree one: mass of non-3-events in C_0 = C - N_C(a) - N_C(b), and in B_0, < 28.01 c_a; 18.7 c_a if
c_a <= 1/200), D19E-XB (correction-free companion budget (9/4)c_a: mass of non-3-events in all of B - b and of
C - N_C(a) <= K'(c_a) c_a, K' = 80.0 at 1/25, 39.0 at 1/200, 36 as c_a -> 0).
NUMERICAL: D19E-SCAN (n=5: q >= 0.0718; n=6: q >= 0.336, c_a <= 0.0263, c_b <= 0.0674; n=2: c_b <= 0.0776;
n=4: c_a <= 0.037).
Remaining degree-one table (c_a in (1/326, 1/25], q = c_a/c_b in (9/326, 1 - 3c_b]):
  n=1 excl. | n=2 q >= 0.2423 | n=3 q > 0.05822 (3.116(f)) | n=4 OPEN, no column constraint, contains all q <= 0.045 |
  n=5 q >= 0.0648 | n=6 q >= 0.2864 | n >= 7 excluded.
Why n = 4, small q, survives every first-order count: the limit c_a -> 0 is a degenerate configuration (A - a exact,
every heavy B/C event with exactly 3 neighbours in A - a, the >= 6 extra covering pairs of D19C-DEG1COVER carried by
light 4-events); budgets allow light mass ~18-39 c_a, Theorem 3.94 only forces c > 1/326: a factor ~20 short.
Files: NOTES.md, scan_nb.py, scan_nb2.py, check_nb.py, check_hs.py, check_c0.py, check_c0g.py, check_xb.py,
consts_nb.py, consts_c0.py (+ .log files, consts_xb.log). Session end 07:24 UTC.
