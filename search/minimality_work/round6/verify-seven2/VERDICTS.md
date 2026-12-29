# Verdicts on round6/seven2 (adversarial referee)

Start: Thu Dec 24 19:09 UTC 2026. Deadline (50 min working time): 19:59 UTC.
Status legend: correct / fixable-gap / wrong / unverifiable. Appended as reached.

Reran check_s2.py: same numbers as claimed (PASS).

## S2-BUDGET -- VERDICT: correct
Re-derived every step by hand.
* SEV-GD re-derived from E g = (Pi_Y + Pi_Z - 1/2 - (3/2)P) g on S_X; with Lemma 1.1 it gives 2Re<g_x|Pi_Y E|g_x> = ||Pi_Y g_x||^2 - 3c_x.
  Edge formula G_yx = 3 s_y s_x + 2 e_y (only triangle-freeness) => |G|^2 - 4|e|^2 = 6 s_x s_y Re G - 9 c_x c_y, sum over N = 6c_x - 9c_x f. (a) OK.
* (b): sum_{non} s_y e_y = -s_x(1-3f)/2, Cauchy-Schwarz, 3 - (1-3f)/(1-f) = 2/(1-f). f = 1 forces s_x = 0. c_x = 0 case OK.
* (c) cyclicity + Hermitian conjugate; (d) sum of (b); (e) sum of (a), Jensen (6+P > 0 follows from (d)), lower bound = Cauchy-Schwarz on
  1 = sum_{x~y} s_x s_y G_xy; (f) 1-f = (6-xi)/9 when |Y| = 10.  In (f) the sum is over c_x > 0 (for c_x = 0 the term can be 0/0): wording only.
* Own check ref_budget.py: 84 realizations (the 21 of rlz.py + 63 random complex splits / blow-ups), 504 ordered pairs, 6620 events with c > 0 and
  24 with c = 0, everything recomputed from (V, ctx, psi): (a) 2.8e-15, (c) 2.2e-15, 9M 2.2e-14, SEV-GD 3.6e-14; slacks of (b), (d), (e), (f) >= -2.1e-15;
  (f) on 60 pairs with |Y| = 10; equality in (d) at 224 pairs (H33-type).  No counterexample.

## S2-SHAPE -- VERDICT: correct
Re-derived (a)-(d) by hand, every term.
* (a) E m = 0, E l = h', E z_N = <l|z_N> l, E g = <l|g> l + (P_b' - 1/2) g on C'. (b) <v_1|g> = (lam - theta)/2 + beta eta; 4||Pi_B E g||^2 removes |eta|^2. OK.
* (c) ||Pi_B h'||^2 = (3/4)a + (beta/2 - tau)^2, <l|Pi_B h'> = (3/4)a + beta^2/2 - beta tau, etc.; all three closed forms OK. Shorter proof for the
  two pairs with A: for r = 1 in general P_AX = 4||Pi_X h||^2 - 2<l|Pi_X h> = ||v_2||^2 - <v_1|v_2> = ||w_X||^2 (Prop 3.75(a)), any realization.
* (d) determinant and the inequality OK.  'd = 19' means the dimension of the span of the events (Prop 3.78(a)).
* Own check ref_shape.py: 180 own models (random complex C', b'; dim R' from x-8 to x-6; random frame), P_XY from its definition on random
  orthonormal bases: all identities <= 5.6e-14 (<= 8e-15 except <b'|P_C' l_perp> = -tau and P_AB at small beta); det = 0 <=> rank 19 in 60/60 models with x = 10; no violation of the last inequality.
* Remark (strengthening, proved): the inequality of (d) gives min(nu_B, nu_C, nu_BC) <= (1 - a/4)/(3 - a) <= 11/32 for every (10,10,10) shape
  (a <= 1/3 by Prop 3.78(f)).  This makes the sampled statement 'some squared cosine <= 0.4 at every shape' of S2-NUM rigorous.

## S2-ZDISC -- VERDICT: fixable-gap (citation only; statement and argument correct)
* Re-derived: (T2) entry (3/4)s s'' + (nu - 1/4)conj(y)y''; involution rho -> -K/conj(rho); components = full class (|rho|^2 = -K) or complete
  bipartite between two full classes; connected case: clique contradicts sum c r = 0; bipartite gives |rho|^2 = K c(Q)/c(P), 1 = K, nu = 1.  OK.
* Gap: 'S_B cap S_C = C psi (Cor 3.56(3) and Cor 3.66(d))' does not cover x = 12.  Cor 3.56(3) is for (10,10,10), (10,10,11); Cor 3.66(d) is about
  the two 10-EVENT contexts of (10,10,12), i.e. (A,B), not (B,C).  Fix: Cor 3.56(1) with the 10-event contexts B and A gives S_B cap S_C = C psi for
  every x (or quote nu_BC < 1 from SEV-BC1).  The same citation is used implicitly in S2-SPARSE and S2-DEG-C, which only quote S2-ZDISC.
* Inputs checked on 180 own models with random orthonormal bases of S_B: (T2) entries 8.0e-16, frame sums 8.9e-16 (ref_shape.py).

## S2-SPARSE -- VERDICT: correct
* Re-derived: |K| >= 3 for nu <= 1/2 (K < -3 or K >= 3), budget sum 2 sqrt(M_iN_i) + sum L'_j <= 9/|K| <= 3, all five cases by hand.
* ref_zcomb.py enumerates ALL component types on 10 vertices (95 for K > 0, 279 for K < 0) with exact vertex costs: with >= 2 components and budget <= 3
  the maximum is 8 edges for K > 0.  For K < 0 one type with 9 edges, K_3 + K_{1,6}, has cost exactly 3 (star centre with u = 1); so the equality
  discussion in case (iv) is needed, and it is right: probability 0 is excluded, and moreover 9/|K| < 3 strictly for K < 0 because nu > 0.
* The disconnectedness from S2-ZDISC is also needed: K_{1,9} (9 edges) fits the budget.
* Text slip in (iv), harmless: a second clique costs >= 2 - D' >= 1 + D, so K_3 + clique costs >= 4 (the written '3 - D + 1 + D'' is garbled).

## S2-DEG-C -- VERDICT: correct
* (a) Re-derived: 3x covered pairs at most, e(D_C^B) >= 45 - 3x = 15, 12, 9 > 8 => nu > 1/2, 1 < K < 3, only K_{p,q} components, at least 2 components.
  ref_zcomb.py (exhaustive types, exact costs) reproduces B_min = 2 sqrt10 (only K_{3,5}, u(P) = 1 on the 3-side), 2 sqrt6 (only K_{2,6}), 4 (only
  K_{2,2}+K_{1,5} with a null star centre); next costs 6.928, 5.292, 4.472.  Unique minimisers => equality needs >= 7 rigid events or a null event: excluded.
  x = 10 with B and C exchanged: SEV-BC1(b) gives (T2) for (C,B) with the same nu, |C| = 10.  OK.
* (b) 9 f_B(c) = n_c - U_c >= 3 and S2-BUDGET(b).  General form tested on the test realizations (|Y| = 10, n_x >= 4): 68 events, max D 3e-16; the 7 events
  that are not (n = 4, U = 1) have D <= -0.0247.
* Fake-event test (ref_events.py): in own seven-plane models with nu = .818...907 there are orthonormal bases of S_B (c_b < 1/9, sums exact) with
  <g_b|Pi_C|g_b''> = 0 on exactly the 15 pairs of a K_{3,5}; they appear from nu = .812 on.  Consistent with (a), no counterexample.
* STRENGTHENING (referee, proved): the proof does not use sum_b c_b r_b = 0.  For a single component K_{p,q} with 9c-masses M, N and rest W = 9-M-N > 0,
  Cauchy-Schwarz on the rest gives 9/K >= [M(9-N)z + N(9-M)/z - 2MN]/W >= 18/(1+R), R = sqrt((9-M)(9-N)/(MN)).  R is decreasing in M, N and along
  M = p-s, N = q-1+s it increases with s for (3,5), (3,4), (2,6), (2,7) (e.g. (3,5): derivative of ln R^2 = 2/((3-s)(5-s)) - 2/((6+s)(4+s)) > 0), so its
  maximum is at M = p-1, N = q: 9/K >= 6.7332 for (3,5), 5.8221 for (3,4), 6 for (2,6), 7.166 for (2,7).  All other types with e >= 15 (e >= 12) cost
  >= 6.928 (>= 6).  Hence nu_*(10) = 1/4 + 3/(2(1+sqrt(14/5))) = 0.8111 and nu_*(11) = 1/4 + 3/(2(1+sqrt(35/8))) = 0.7352 (nu_*(12) = 7/12 unchanged:
  with two components the phases can cancel the sum).

## S2-DEG34 -- VERDICT: correct
* Re-derived: 81M = (30+k) - sum u_x|N_Y(x)| - sum u_y n_y + sum_{x~y} u_x u_y >= 22 + k and 81M = 27 + 9P - 36S, so 9P >= k - 5 + 36S.  Equality: S = 0 gives
  sum_{x!~y} s_x<g_x|E g_y> = 0, so f_X(y) = 1/3, n_y - U_y = 3 for positive y; y_0 with 0 < u < 1 has n = 4 (since u_y > 0 => n_y = 4), U = 1, so it has a
  neighbour x with u_x > 0, against sum_{x~y} u_x u_y = 0.  Strict.
* Pair count 30 + 3k >= 45 - e.  Exhaustive exact-cover search (14834 nodes): K_10 has no decomposition into five K_4 and five K_3, so e = 0 => k >= 6.
* Chain checked on 487 random bipartite graphs with random deficits: no violation.  Vacuous on known realizations (none has two 10-event contexts).

## Not claimed as proved: spot checks only
* S2-NUM (numerical): the logs lm_*.log contain the quoted numbers (1.7e-4 / 1.7e-4 / 6.6e-3, 1217 / 1217 / 551 starts, median 7.7e-3); model.py gives rank 19, PSD,
  tr(ABC) = 0; short reruns with new seeds (15 s each) give 1.7e-4 for (B,C) (375 starts) and 6.9e-3 for all pairs (143 starts, median 7.7e-3).  Guidance only.
* S2-LP (dead end): lp_ab2.py reruns to the same picture (violation 0.00 almost everywhere, 9.99 = infeasible at a = .005, beta_B = .95).
* (E1) of NOTES entries 5 and 7, which the attack agent marked as not checked: it is a correct rewriting of Prop 3.75(d) (9f_A(b) = n_b - U_b,
  sum_{a~b}|lam_a|^2 = U_b, <v_1|g_b> = lam_b); (E1') follows by algebra; U_b + U_c <= 1 on B-C edges is triangle-freeness.  ref_e1.py: the general form
  c_x(n_x - 3 - U_x) = |phi_x|^2 U_x - conj(phi_x)<v_1|g_x> on 175 events of the 7 rank-one 10-contexts in the test set, error 3.0e-15.
* No claim has an id prefixed R5-.

## SUMMARY TABLE (19:19 UTC, all claims done)
| id | verdict | note |
|---|---|---|
| S2-BUDGET | correct | every step re-derived; 84 realizations, 504 ordered pairs, no violation |
| S2-SHAPE | correct | every step re-derived; 180 own complex models; extra: min(nu_B, nu_C, nu_BC) <= 11/32 for (10,10,10) |
| S2-ZDISC | fixable-gap (citation only) | for x = 12, S_B cap S_C = C psi is Cor 3.56(1), not Cor 3.56(3) / 3.66(d); statement unchanged |
| S2-SPARSE | correct | exhaustive enumeration of all component types; equality case for K < 0 is needed and handled |
| S2-DEG-C | correct | exhaustive enumeration reproduces nu_*; strengthened by the referee to nu_*(10) = 0.8111, nu_*(11) = 0.7352 |
| S2-DEG34 | correct | counting and strictness re-derived; no K_10 = 5 K_4 + 5 K_3 (exhaustive) |
Scripts: ref_budget.py, ref_shape.py, ref_zcomb.py, ref_events.py, ref_e1.py (logs *.log).
What the verified claims leave open is as stated in the attack summary, with the larger nu_* values above.
