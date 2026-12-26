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

## entry 1 (07:10): refined DEG1-NB; |N_A(b)| <= 6 (PROVED, hand proof)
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
