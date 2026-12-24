# Verdicts on round6/seven2 (adversarial referee)

Start: Thu Dec 24 19:09 UTC 2026. Deadline (50 min working time): 19:59 UTC.
Status legend: correct / fixable-gap / wrong / unverifiable. Appended as reached.

Reran check_s2.py: same numbers as claimed (PASS). (19:14 UTC)

## S2-BUDGET -- VERDICT: correct  (19:14 UTC)
Re-derived every step by hand.
* SEV-GD re-derived from E g = (Pi_Y + Pi_Z - 1/2 - (3/2)P) g on S_X; with Lemma 1.1 it gives 2Re<g_x|Pi_Y E|g_x> = ||Pi_Y g_x||^2 - 3c_x.
  Edge formula G_yx = 3 s_y s_x + 2 e_y (only triangle-freeness) => |G|^2 - 4|e|^2 = 6 s_x s_y Re G - 9 c_x c_y, sum over N = 6c_x - 9c_x f. (a) OK.
* (b): sum_{non} s_y e_y = -s_x(1-3f)/2, Cauchy-Schwarz, 3 - (1-3f)/(1-f) = 2/(1-f). f = 1 forces s_x = 0. c_x = 0 case OK.
* (c) cyclicity + Hermitian conjugate; (d) sum of (b); (e) sum of (a), Jensen (6+P > 0 follows from (d)), lower bound = Cauchy-Schwarz on
  1 = sum_{x~y} s_x s_y G_xy; (f) 1-f = (6-xi)/9 when |Y| = 10.  In (f) the sum is over c_x > 0 (for c_x = 0 the term can be 0/0): wording only.
* Own check ref_budget.py: 84 realizations (the 21 of rlz.py + 63 random complex splits / blow-ups), 504 ordered pairs, 6620 events with c > 0 and
  24 with c = 0, everything recomputed from (V, ctx, psi): (a) 2.8e-15, (c) 2.2e-15, 9M 2.2e-14, SEV-GD 3.6e-14; slacks of (b), (d), (e), (f) >= -2e-15;
  (f) on 60 pairs with |Y| = 10; equality in (d) at 224 pairs (H33-type).  No counterexample.

## S2-SHAPE -- VERDICT: correct  (19:16 UTC)
Re-derived (a)-(d) by hand, every term.
* (a) E m = 0, E l = h', E z_N = <l|z_N> l, E g = <l|g> l + (P_b' - 1/2) g on C'. (b) <v_1|g> = (lam - theta)/2 + beta eta; 4||Pi_B E g||^2 removes |eta|^2. OK.
* (c) ||Pi_B h'||^2 = (3/4)a + (beta/2 - tau)^2, <l|Pi_B h'> = (3/4)a + beta^2/2 - beta tau, etc.; all three closed forms OK. Shorter proof for the
  two pairs with A: for r = 1 in general P_AX = 4||Pi_X h||^2 - 2<l|Pi_X h> = ||v_2||^2 - <v_1|v_2> = ||w_X||^2 (Prop 3.75(a)), any realization.
* (d) determinant and the inequality OK.  'd = 19' means the dimension of the span of the events (Prop 3.78(a)).
* Own check ref_shape.py: 180 own models (random complex C', b'; dim R' from x-8 to x-6; random frame), P_XY from its definition on random
  orthonormal bases: all identities <= 7.8e-15; det = 0 <=> rank 19 in 60/60 models with x = 10; no violation of the last inequality.
* Remark (strengthening, proved): the inequality of (d) gives min(nu_B, nu_C, nu_BC) <= (1 - a/4)/(3 - a) <= 11/32 for every (10,10,10) shape
  (a <= 1/3 by Prop 3.78(f)).  This makes the sampled statement 'some squared cosine <= 0.4 at every shape' of S2-NUM rigorous.

