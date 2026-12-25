# VERDICTS for r1seven (round 8)

Start: 2026-12-25 12:51:09 UTC. Deadline: 2026-12-25 13:51:09 UTC.

Note: session paused from about 12:54 to 18:08 UTC (external). Working time used before the pause: about 3 min.
Revised deadline (working time): 2026-12-25 19:06 UTC.

Files read: CONTEXT2-8, exclusions/13 (3.74, 3.75, 3.78, 3.84, 3.85, 3.89-3.91, 3.97-3.99), r1seven/NOTES.md, the
four bb_tail programs.

## R1-TAIL-AN (proved): CORRECT  (18:15)
Re-derived every input. theta_AX^2 = (nu_X - 1/4)^2 + 3a/4 from 3.78(d) (h8 + h9 = nu_X - 1/4, h8 h9 = -3a/16 < 0);
theta_BC = |nu_BC - 1/4| from 3.84(b) (eight cosines 1/2 and sqrt(nu_BC); for x = 11, 12 B' still has 9 cosines).
Constraint (ii): b' = w + w', l_perp = q + q' (all in R - N), <w|q> = <b'|P_C1 l_perp> = -tau (3.78(f)), cross terms vanish,
||w'||^2 = 1 - nu_BC, ||q'||^2 = (1-a) - (nu_C - 3a/4); (beta+tau)^2 = nu_B + tau^2 >= 4 beta tau = 3a/2. Correct.
(a): if nu_B >= 1/4, theta^2 <= 9/16 - 3a/8 + 9a^2/16 <= 9/16 - 3a/16; else < 1/16 + 1/4. Correct (same for C).
(b): (nu_X - 1/4)^2 > 5/16 - 3a/4 >= 1/16 forces nu_B, nu_C > 1/2 against 3.74(d). Correct.
(c): nu_BC >= 13/20, a <= 7/37, eps <= 21/148, 4/25 - 21/148 = 67/3700, g decreasing, g(21/148) = 0.27646 > 1/4.
Every number recomputed. x = 10 symmetry: checked that (i) for the C-role is the identity tau_C^2 = nu beta_B^2 and (ii)
for the C-role is again the Gram condition of 3.97(d). Correct.

## R1-TAIL-BB (computer-assisted): CORRECT  (18:15)
Domain: the condition a + tau^2/nu + (beta+tau)^2/(1-nu) <= 1 is exactly "some nu_C satisfies (i) and (ii)"; (i), (ii)
are necessary (Cauchy-Schwarz in C_1 and in C_1^perp, re-derived above), beta <= ||l_perp|| <= 1, a <= 1/3 (3.78(f)),
0 < nu < 1 (3.84(b)); for x = 10, nu_C = 3a/4 + tau^2/nu exactly (tau = beta_C sqrt(nu) from 3.97(d)).
Box bounds checked by hand: g_low uses tmin = 3a0/(8b1), nu1, 1-n0 (all monotone the right way); theta^2 upper bounds
take endpoint maxima of convex functions; for (f) the extra bound tau^2 <= (beta+tau)^2 <= 1 - nu is valid by (ii);
sqrt_up returns r with r^2 >= x checked exactly. Decisions are exact (Fractions).
Re-runs: bb_tail_r1.py 371 1000 PROVED (8379 boxes), bb_tail_r1c.py 1 3 777 1000 PROVED (227), bb_tail_sum10.py 63 50
PROVED (3775); negative controls 37/100 and (3/10, 0.777) fail at the reported points.
Independent program ref_bb.py (own interval bounds, nu_C range from (i)/(ii)/(iii), 8-way splits, integer isqrt):
(d) 0.371 PROVED (9649 boxes); (e) 1/3 for nu >= 0.777 PROVED (889), also for nu >= 0.7769; (f) 1.26 PROVED (2865),
also 1.251 (6337); controls (d) 0.37 and (e) 3/10 fail. [My first version of (f) lacked the bound tau^2 <= 1 - nu and
could not close the corner (a, beta, nu) -> (0, 0, 1); with it, it closes.]
Consequences: def > 1 - (4/3)t via 3.89(b), tr|Theta_AB| = tr|Theta_BA| = theta_AB; nu_*(10) = (3+2 sqrt10)/12 = 0.777046
> 0.777; 5/9 < (|I|-|N|)/9 + delta(N) with delta <= 1/9 gives |I| - |N| >= 5. Correct.

## R1-DEG4 (proved): CORRECT  (18:18)
(1) u_a = 4||Eg_a||^2 = 4|lambda_a|^2 ||h||^2 summed over A gives ||h|| = 1/2; y_a unit; sum y_a y_a^* = diag(9,1) since
sum_a s_a lambda_a = <l|psi> = 0. Edge formula 2<Eg_a|g_w> = <g_a|g_w> - 3 s_a s_w holds for every cross pair (triangle-
freeness); expanding Pi_A g_w over N_A(w) and pairing with psi and l gives Lambda_N x_w = (3 s_w, lambda_w). Correct.
(2) (1 - 2E) l = 2l - 2 Pi_Y l - 2 Pi_Z l (Pi_A l = l, P l = 0), so delta_w = -2<Pi_Z l|g_w>; sums correct; the seven-
plane values are ||w_B||^2, ||w_C||^2 of 3.78(c) = Delta_AB, Delta_AC by 3.97(c) (w_X = 2 Pi_X Pi_{X^c} l in 3.75).
(3) M x_w = delta_w e_2; M_11 = n - 3 - U > 0, M_22 = U - 1 < 0; row 1 forces M_12 != 0; row 2 gives
|delta| = s(|M_12| + K/|M_12|); |M_12| <= T; t + K/t decreasing on (0, sqrt K]. Correct.
Checks (own code ref_events.py, all 22 realizations of rlz.py incl. degenerate and split): 7 rank-one 10-event
contexts, 175 outside events: frame 1.2e-14, u = |lambda|^2 1.0e-14, GF identity 4.4e-15, delta = -2<Pi_Z l|g> 1.1e-15,
sum |delta|^2 = 4||Pi_Y Pi_Z l||^2 1.3e-30, sum s delta 8.5e-17, ||h|| = 1/2 5.6e-16. CAVEAT on the evidence: all 61
events with n_w >= 4 there have U_w = 1 (to 6e-15), so K_w = 0 and (3) is tested only at its trivial boundary. The
2x2 algebra of (3) was therefore tested synthetically (ref_alg.py: 13259 random instances, |delta| formula to 5.8e-15
relative, no violation of |delta|^2 >= 4cK, |M_12| <= T, or the sharper T-bound).

## R1-DEG1 (proved): CORRECT  (18:18)
M_11 = -2 - u_a, M_22 = u_a - 1, M_12 = 3 s_a conj(lambda_a); multiplying row 2 by 3 s_a conj(lambda_a)/s_w gives
(1-u)u - (1-u)(2+u) = -2(1-u) = -18 c_a, so delta_w = -6 s_a s_w / conj(lambda_a). Correct. Budget = (2) + (3).
No degree-one event in the test realizations; ref_alg.py: 2175 random n = 1 instances, relative error 8.4e-16.
The remark "n_w in {2,3} can have delta = 0" is only a consistency remark (det M = 0 is attainable); not used.

## R1-AROW (proved): CORRECT  (18:18)
Re-derived: Pi_B h = (sqrt3/2) alpha y_N + (beta/2 - tau) b', Pi_C h = -(sqrt3/2) alpha z_N + beta w + q/2 (from
h of 3.97(a)); <y_N|g_a> = mu_a/2 + (sqrt3/2) alpha lambda_a, <z_N|g_a> = mu_a/2 - (sqrt3/2) alpha lambda_a,
<b'|g_a> = beta lambda_a, <w|g_a> = -tau lambda_a, <q|g_a> = (nu_C - 3a/4) lambda_a; 2<Pi_B h|g_a> =
(sqrt3/2) alpha mu_a + nu_B lambda_a; 4||Pi_B h||^2 = (beta + 2tau)^2 = nu_B + Delta_AB; 4||Pi_C h||^2 = nu_C + Delta_AC.
The two rows, their sum (= F4) and 9 m_AB = 3 - nu_B + sum_{a~b} u_a |phi_b|^2 all follow. Correct.
Own synthetic check ref_synth.py (60 synth_bc models, x = 10, 11, 12, b' rephased so beta > 0): AROW per-vector
identity 2.0e-15, Delta_AB = ||2 Pi_B Pi_C l||^2 4.3e-15, Delta_AC = ||2 Pi_C Pi_B l||^2 6.8e-15, closed forms of
3.97(c) 7.1e-15, <w|q> = -tau 2.5e-15, theta_AB, theta_AC from actual principal cosines vs sqrt((nu-1/4)^2 + 3a/4)
4.2e-15, theta_BC = |nu_BC - 1/4| 3.8e-15, mu = nu_B + nu_C - 1/2, ||h|| = 1/2; constraints (i), (ii), (iii), a <= 1/3,
nu_B <= beta never violated; (i) is an equality for x = 10 (2.7e-16).

## R1-DD (proved): CORRECT (with one presentational remark)  (18:18)
General identity: Pi_A(Pi_B + Pi_C)Pi_A = Pi_A E Pi_A + Pi_A/2 + (3/2)P and Pi_A E Pi_A = (Pi_A h) l^* Hermitian rank
<= 1, so Pi_A h = mu l, mu = <l|h> real, |mu| <= 1/2. Entry (a, a') correct. mu = nu_B + nu_C - 1/2 (3.74(d)) in
(-1/2, 1/2]. (a) correct. (b) re-derived: inputs sum c r = 0, sum c |r|^2 = 1 hold for r = lambda/s (positivity needed
to define r); connected Z_A gives one class (sum = rho != 0) or two classes forcing K' = 1; cost analysis (i)-(v) of
3.97(f) uses only these, u(A) = 1 and the budget 9/|K'| <= 3 (strict when cliques occur, since then mu < 0 and
|K'| > 3); a forest with >= 2 components on 10 vertices has <= 8 edges. (c) 45 - 8 = 37. Correct.
Remark: Z_A is defined only when mu != 0; if mu = 0 there is no doubly uncovered pair and (c) holds with 45.
Numerics (own ref_events.py): general identity 1.2e-15, Pi_A h = mu l 1.7e-16, Im mu 2.8e-17 on the 7 contexts.

