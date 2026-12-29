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

## R1-TRINE (proved): FIXABLE GAP  (18:21)
(a) beta beta_C = 3a/4 and beta^2 + beta_C^2 <= 3/4 - 3a/2 (3.97(d) at sqrt(nu) = 1/2), a <= 1/4, Delta_BC =
9a^2/2 + 3a S - 3a/2 with S in [3a/2, 3/4 - 3a/2], so Delta_BC in [9a^2 - 3a/2, 3a/4] (upper end iff d = 19), <= 3/16;
theta_BC = 0; full covering of B by C from 3.84(b)/3.97(f), and of C by B from (T2) for (C, B) with nu_BC = 1/4
(<g_c|Pi_B|g_c''> = (3/4) s_c s_c'' != 0); 3.97(h), 3.91(f) correctly cited. All correct EXCEPT:
GAP: "at least three C-events (and three B-events) have >= 4 neighbours in the other context" does not follow from
sum_c C(|N_B(c)|,2) >= 45: one event of degree 7 already gives C(7,2) - 3 = 18 >= 15, and the full covering of K_10 is
achievable with ONE set of size >= 4: N_B(c_1) = B - {z} (size 9, allowed since f_B < 1 only needs c_z > 0) and five
triples {z, i, j} covering the nine pairs zi. So the covering argument gives only "at least one".
FIX / corrected statement: "... so sum_c C(|N_B(c)|,2) >= 45 and sum_b C(|N_C(b)|,2) >= 45; in particular at least one
C-event and at least one B-event have >= 4 neighbours in the other context (45 > 30); each C-event with >= 4
B-neighbours has Delta_B(g_c) <= 0 (3.97(h))". The sentence is not used elsewhere (summary and table do not use it).
(b) correct: e = 0 in 3.91(g) for (X, Y) = (B, C) gives k >= 6 and 9 Delta_BC > k - 5; Delta_BC <= 3/16 gives
k - 5 < 27/16, k = 6, and 3a/4 >= Delta_BC > 1/9, a > 4/27. Same with B, C exchanged (x = 10). Correct.

## R1-CONS (proved): FIXABLE GAP (one rounded constant)  (18:21)
(1) correct (3.90(b) needs only a 10-event base; tr|Theta_BA| = theta_AB, tr|Theta_CA| = theta_AC, tr|Theta_CB| =
theta_BC for x = 10; R1-TAIL-AN(a) and theta_BC = |nu_BC - 1/4| < 3/4).
(2) correct (Cor 3.85; 3.90(a) would give theta_AB, theta_AC > 7/12 = 0.5833 > sqrt5/4 = 0.5590).
(3) def > 1 - (4/3)(0.371) = 0.505333 > 0.5053: correct; |I| - |N| >= 4 (9(0.50533) - 1 = 3.548), |N| <= 3, |I| >= 5,
six others, kappa > 0.625444/1.121 = 0.557935 > 0.5579 (SEV3-COV(d), verified round 7): correct.
GAP: "delta(N_D(I)) > 0.0609 if |I| = |N_D(I)| + 4": from t = 0.371 one gets only delta > 0.505333 - 4/9 = 0.060889,
which is < 0.0609. FIX: either state delta > 0.0608, or use the sharper certificate min(theta_AB, theta_BC) < 0.37099,
which I proved with both programs (bb_tail_r1.py 37099 100000: 8703 boxes; ref_bb.py d 37099/100000: 10009 boxes);
then def > 0.505347 and delta > 0.060902 > 0.0609, and the statement holds as written. (The true supremum is about
0.37091: bb_tail_r1.py 3709 10000 fails near (a, beta, nu) = (0.18192, 0.28278, 0.6209), and the exact rational x = 10
point a = 568/3125, beta = 1399/5000, nu = 6209/10000 has g < 1 and min(theta_AB, theta_BC) = 0.37090.)
(4) correct: theta_AB >= 0.371 => theta_BC < 0.371 => nu_BC < 0.621 < nu_*(11) = 0.65825 < nu_*(10) = 0.77705; for x = 10
3.97(g) with B, C exchanged.
(5) correct: SEV3-COV(d) and theta_WX < 3/4 give kappa > 7/18 (trivial if kappa >= 8/9); c < 1/9 (Cor 3.2) gives
|Cov(a)| >= 4.

## R1-TAIL-NUM (numerical): FIXABLE GAP (two inaccurate descriptions; reproducibility otherwise confirmed)  (18:22)
Re-runs of the attack scripts: tails_r1.py (max sum 1.2417, max min(AB,AC) 0.4530), tails_pairs.py (0.3649 / 0.4493),
tails_r1b.py 10 300 (max min of all three = 0.370670 at a = 0.18226, beta = 0.29454, nu = 0.62067, nu_C = 0.22344).
Own reproduction (ref_num.py grid 161x400x400 + SLSQP; ref_num2.py exact rational point and explicit geometry):
* sup min(theta_AB, theta_BC) is about 0.37091 (SLSQP: a = 0.18176, beta = 0.2798, nu = 0.62091, on g = 1; there
  theta_AC = 0.3697, nu_B = 0.2146, nu_C = 0.2320). Exact x = 10 point with g < 1: a = 568/3125, beta = 1399/5000,
  nu = 6209/10000, min = 0.37090. bb_tail_r1.py 3709 10000 fails, 37099 100000 proves: sup in (0.37090, 0.37099).
  So "[0.3703, 0.371)" is right, but "at the optimum all three theta are about 0.3707 (a = 0.182, nu_B = nu_C = 0.223)"
  describes the optimum of min(theta_AB, theta_AC, theta_BC) (= 0.370670, reproduced), not of min(theta_AB, theta_BC).
  The relaxed (x = 11, 12) and x = 10 feasible sets in (a, beta, nu) coincide (lo <= hi iff g <= 1 and lo + nu_B <= 1),
  so "the same for x = 10, 11, 12" is right.
* sup min(theta_AB, theta_AC) about 0.45: reproduced (grid 0.4549, x = 10 and relaxed).
* x = 10 sum sup 5/4 at degenerate corners: consistent (grid 1.2491 near (a, beta, nu) = (0, 0.006, 0.999); proved < 1.251).
* x in {11, 12}: "the sum reaches about 1.484" is only a lower bound and badly understates: in the relaxed domain the
  grid gives 1.7255, and an explicit x = 11 TAIL GEOMETRY (b' = e1, C_1 = span(cos t e1 + sin t e3, e2), l_perp along
  x1 e1 + e2 + x3 e3, alpha from the triple constraint 3.78(b)) gives theta sums 1.708, 1.740, 1.7475 (t = 0.2, 0.1,
  0.05): the supremum is 7/4, approached as a, beta -> 0, nu_BC, nu_C -> 1 (theta = 1/4, 3/4, 3/4).
* "given nu_BC >= 7/12 or >= 0.658, theta_AB still reaches 0.376 or 0.36": reproduced (SLSQP maxima 0.3815 and 0.3602;
  0.3601 at nu_*(11) = 0.65825; 0.3238 at nu >= 0.777, consistent with R1-TAIL-BB(e)).
Corrected statement: sup min(theta_AB, theta_BC) in (0.37090, 0.37099), attained near a = 0.182, beta = 0.280,
nu_BC = 0.621 (theta_AC = 0.370 there); sup min of all three = 0.37067 (all equal, nu_B = nu_C = 0.223); for x = 11, 12
the sum of the three theta has supremum 7/4 (degenerate corner), not about 1.48. No proved claim depends on these.

Addendum R1-TRINE (18:25): own explicit nu_BC = 1/4 models (ref_trine.py: psi + 7 trines + N + R', Gram-feasible
(a, beta_B, beta_C) with beta_B beta_C = 3a/4; 1956 models): Delta_BC from projectors = 4 nu_B nu_C - 3a/2 to 4.3e-15,
always in [9a^2 - 3a/2, 3a/4], max a = 0.2479 <= 1/4, theta_BC = 0 to 3.3e-15. Combinatorial check of the gap: the
family {0..8} + {9,0,1}, {9,2,3}, {9,4,5}, {9,6,7}, {9,8,0} covers all 45 pairs of a 10-set with ONE set of size >= 4.

Addendum R1-DD (18:26): two presentational remarks, no change of substance. (1) "(General.) For any context A with
r = 1": r is defined for 10-event contexts (3.74(b)), and |mu| <= 1/2 uses ||h|| = 1/2, i.e. |A| = 10 (for a context of
n events with E of rank one on S_A, ||h|| = sqrt(n - 9)/2). All uses are for 10-event A. (2) The range of K' (K' >= 3 or
K' < -3) is exactly the range of K in 3.97(f) under nu_BC <= 1/2, so the component/cost analysis verified in round 6
(ref_zcomb.py: maximum 8 edges) applies verbatim.

Addendum R1-TAIL-AN / R1-TAIL-BB (18:27): counterexample hunt on 59786 random REAL tail geometries (ref_hunt.py;
x = 10, 11, 12, dim(R - N) = x - 7 or x - 6, alpha from the triple constraint): no violation of (i), (ii), (iii),
a <= 1/3, nu_B <= beta, tau = 3a/(8 beta); maxima found: theta_AB 0.7495, theta_AC 0.7485 (< 3/4, bound (a) is tight in
the limit a -> 0), min(AB,AC) 0.4529, min(AB,BC) 0.3680, x = 10 min(AC,BC) 0.3677, x = 10 sum 1.2495, theta_AB with
nu >= 0.777: 0.3178; all within the proved bounds.

## SUMMARY TABLE (18:27 UTC; working time used about 22 min of 60)
| claim        | status claimed     | verdict      | note |
|--------------|--------------------|--------------|------|
| R1-DEG4      | proved             | correct      | re-derived; GF/delta identities to 4e-15 on 7 contexts; (3) only trivially tested on realizations (all U_w = 1), algebra checked on 13259 synthetic instances |
| R1-DEG1      | proved             | correct      | algebra re-derived; synthetic check 8e-16 |
| R1-TAIL-AN   | proved             | correct      | every step and number recomputed; x = 10 symmetry checked |
| R1-TAIL-BB   | computer-assisted  | correct      | exact Fractions; re-runs reproduce; independent ref_bb.py proves (d) 0.371, (e), (f) 1.26 (even 1.251) |
| R1-TAIL-NUM  | numerical          | fixable-gap  | optimum of min(AB,BC) is 0.37091 (not the all-three point 0.37067); x = 11, 12 sum sup is 7/4, not ~1.48 |
| R1-DD        | proved             | correct      | remarks: "any context with r = 1" means 10-event (for |mu| <= 1/2); Z_A needs mu != 0 |
| R1-AROW      | proved             | correct      | re-derived; synthetic check 2e-15 |
| R1-TRINE     | proved             | fixable-gap  | "at least three degree->=4 events" does not follow (one 9-set + five triples cover K_10); correct: at least one |
| R1-CONS      | proved             | fixable-gap  | delta(N) > 0.0609 needs the sharper certificate min(theta_AB, theta_BC) < 0.37099 (proved here by both programs) or read > 0.0608 |
No claim is wrong; no PRIOR- claims. Scripts: ref_bb.py, ref_events.py, ref_alg.py, ref_synth.py, ref_num.py, ref_num2.py,
ref_trine.py, ref_hunt.py (this folder).
