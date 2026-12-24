# VERDICTS, referee of round6/d19

Start: Thu Dec 24 19:16:38 UTC 2026. Deadline (50 min working time): 20:06:38 UTC.
Status legend: correct / fixable-gap / wrong / unverifiable.

- 19:17 read CONTEXT2-6, NOTES.md, exclusions/13 (1-5, 3.72, 3.82-3.83, Sec 9), exclusions/01; reran the attack scripts (logs rerun_*.log here).
- First pass by hand: every algebraic step of R6-MIN (steps 1-5), ORD, GOOD8, Z9, ORDFORM, FAR, PINT/COV, SIG re-derived without finding an error
  so far; independent numerical checks and exact certificate checks follow below.

## R6-MIN: CORRECT (19:22)
Every step re-derived by hand:
* Step 1: the sum over b != b' with n >= 1 equals sum_{b != b'}(|X|^2 - 2ss'Re X + n cc') because X = 0 and n = 0 on the other pairs; diagonal X_bb = p_b,
  n_bb = k_b. Gives (1) exactly.
* Step 2: S0^2 + D^2 = 1, S0 D + D S0 = 0, S0 w = Ew - w/2 on S_A cap psi^perp, so P9 D P9 = P9(ED + DE)P9 (Dpsi = Epsi = 0) and |P9DP9|_F <= 2|EP9|_F.
  3 - 3c + (9/8)c^2 + t/2 + (3/4)c + (5/8)eps is right (e_a <= |E g_a| <= 1/2).
* Step 3: all four statements (gam formula, gam^2, d^2 <= u g, upper bound) follow as written; only c_x > 0 on A9 and N(x) independent are used.
* Step 4: 24 - 81/4 = 15/4; replacing n_K by n = max before linearising is legitimate since the numerator is positive.
* Step 5: c-terms -3 + 3/4 + 4 = 7/4; lam-terms -(2/3)lam eps + 12 lam c = (2/3)lam eps; every term increasing for 0 < eps < 1.
Numerics (v_min.py, own code): 270 (10-event context, removed event) cases including six random complex blow-ups and splits of an H33 point with c_a down to
2.2e-6. There |B| = |C| = 12, so 12/n - 1 = 0 and the aggregated inequality must hold with both sides -> 0: slack 7.3e-4 at c = 2.2e-6, i.e. all constant
terms are right. Identities <= 2.5e-14, no inequality violated (rigid removed events, eps = 1, are outside the domain of step 5).
Scalar inequality in interval arithmetic (40 digits): RHS - 1/5 = -3.871e-4 at c = 1/326; RHS - 1/11 = -4.186e-4 at c = 1/1050. (1/325 already fails; for
n = 11 the proof even gives c > 1/1043.) Citations Thm 1.6, Cor 1.5, Prop 3.83(b) are used correctly. Covers (10,10,10), (10,10,11), and the 10-context of
(10,11,11), not (10,10,12).

## R6-ORD: CORRECT (19:22)
Certificate rebuilt from the meaning of the relations (v_cert.py, own code): S is positive definite over Q (all 7 leading principal minors > 0, integer Bareiss,
not LDL^T); all 17 linear relations hold on 21600 samples (<= 7.2e-16, also complex / degenerate / split realizations); lam_18 = -6; <S,G> = slack to 2.6e-15.
The strict sign follows from S > 0 and G >= 0, G != 0. N_Y(x) in N_Y(x') excludes the path (triangle x', y, z). Holds also with probability-0 events.

## R6-GOOD8: CORRECT (19:22)
(a) Five certificates verified in the same independent way (sizes 7, 10, 10, 10, 10; all leading minors > 0). In-star = out-star with Y, Z exchanged; every
orientation of a 2-star or triangle is covered. (b), (c) re-derived, and brute force over all graphs on 6 vertices (v_cover.py): every graph with cover number
>= 3 contains 3K2, a 2-star plus a disjoint edge, or K4 (tau-critical graphs with tau = 3 have <= 6 vertices); LP minimum of the total u is 1.0000 there (strict
bounds give > 1) and 0.75 for non-star graphs. (d), (e) checked. Note: (c) counts "no bad pair" as a star.

## R6-Z9: CORRECT, one side remark wrong (19:24)
(a)-(d) re-derived; own synthetic d = 19 check (v_misc.py: 30 random complex triples x 6 orderings): sigma_9 >= 1.4e-3, sigma_10 <= 8.8e-16, kernels 5.8e-16, cofactor
matrix = alpha s_X s_Y^T to 7.9e-14, all minors nonzero. Citations Thm 1.6, Cor 1.5, Cor 3.56(3) say what is used (convention: probability-0 events deleted).
WRONG REMARK in the proof text and in NOTES entry 2: "(a) and (b) are equivalent to the vanishing of the last term of the global identity (Sec 9)". Only "last term = 0 => (a),(b)"
holds. Counterexample to the converse: generic 10-dim subspaces through psi in C^20 have rank Z = 9, the right kernels and the adjugate formula, but |P_J V_Y| = 0.79.
Fix: replace "are equivalent to" by "follow from" (in d = 19 both hold, since J = 0).

## R6-ORDFORM: CORRECT (19:24)
Pi_Y Pi_Z = (S0 + S0^2 - S0 D)/2 re-derived; both formulas checked on 300 random complex projector triples (only psi in all three spans is needed): 3.6e-15, 4.1e-15.
Set version re-derived; |Pi_X E^2 Pi_X| <= trace = 1/4 for |X| = 10 (norm bound attained on test contexts). All 48 path-free (R, S) with |X| = 10, |R| <= 4 satisfy it.

## R6-FAR: CORRECT (19:24)
(a), (b) re-derived. 255 non-empty far sets: min(u_x - m(S)) = -4.7e-15 (equality occurs); pair bounds hold; 186 far set pairs (exhaustive |R| <= 3, one 10-event context): slack >= 0.11.
Corollary 3.4 does give 9c_x m <= u_x (both its parts), so the sharpening is as stated. Table: r = 2: s <= 5; r = 3: s <= 3; r = 4, 5: s <= 2; r = 6..9: s <= 1; r = 10: no s
(8*9*(s-1) + 9(s+8) < 81 fails already for s = 1), so "r >= 6 allows s = 1" should read "6 <= r <= 9".

## R6-PINT: CORRECT (19:24)
Identity, sign, COV and the nine-rigid-events consequence re-derived. Own check on 26 realizations (5 further complex blow-ups): identity 9.1e-15, COV slack >= 0. On the 7 ordered pairs with
nine rigid A-events: p_b = 3c_b (6.9e-16), K4 = 1/2 (1.2e-15), x = n (6.2e-15), 1/2 - 6 sum c^2 = sum cc'n(n-1) (2.1e-15).

## R6-SIG: CORRECT (19:24)
Re-derived (tr S^2/2 = tr E^2/2 - tau + 9/4, tr(S R_A) = 2tau - 9). 200 random triples of rank 9 in C^18: 5.9e-15; 100 constructed equality cases R_A = -sign S: gap 2.9e-15, [E, A'] = 7e-16.
(3/2)tr E^2 + tr E^3 = 3/4 is sum f(f-3/2)^2 = (n-27)/4 with n = 30 (checked as 4 tr_W (3/2+E)E^2 = n - 27 on all realizations, 4e-14).

## R6-REF1 (status refuted): CONFIRMED EXACTLY (19:26)
From the rational certificate of (11,11,14): events 34, 35 of the 14-event context have no path 34 - ctx1 - ctx0 - 35 (the same as 35 - ctx0 - ctx1 - 34), the other order has one, and
u + u' = 0.935019 < 1 with exact rational c. ("Two ordered pairs" are the two readings of this one missing path.) Citation: "Lemma 3.72" is Proposition 3.72.

## R6-NUM (status numerical): REPRODUCED (19:26)
All attack SDP scripts rerun (rerun_num.log): every quoted number agrees. Own SDP with independently generated relations (v_models.py): 0.4011, 0.6165, 0.6473, 0.7948, 0.9698, 3-star 0.7870.
Counterexample hunt: each optimal Gram matrix was turned into a genuine subspace model (S_Y = span(psi, Pi_Y x_i), S_Z likewise); all relations hold to 1e-11 and sum c stays below the
certified mu (0.177661 < 8/45, 0.264829 and 0.261409 < 4/15, 0.245017 and 0.225575 < 1/4). So the bounds are true and nearly optimal for the 1 + 3m vectors.
