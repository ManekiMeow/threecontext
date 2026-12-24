# round2/dim19 NOTES (running log; newest entries at the bottom)

## 2026-12-23 entry 0: setup
Read CONTEXT2.md (incl. ROUND 2 UPDATE + CACHING RULE), exclusions/13 (full), 01, 02, 03, 06, 07, 08, 11, RESULTS sec 3.
Direction: d = 19, contexts (10,10,10), all three pairs in general position (9 blocks each, no sectors).

### Observation O1 (dead-end warning, proved): trace-level + per-event identities cannot give a contradiction.
The projection model of exclusions/03 (nine identical real line blocks: beta at 0, gamma with <beta|gamma> = 1/3,
alpha || beta - gamma; ranks 9,9,9 in W = C^18, tr(A'B'C') = -1, E^2 = 1/36 on W) together with ANY orthonormal
bases of S_A, S_B, S_C having all |<psi|g>|^2 = 1/10 satisfies simultaneously:
 * all three slack identities of Thm 3.53(a) (they are equivalent to 2 Re tr(A'B'C') = -2 given the ranks),
 * every per-event identity of Thm 3.53(d) / Lemma 1.1 (||E g||^2 = (1-c)/36 = (1-9c)/4 iff c = 1/10),
 * the three per-context budgets tr(E^2 A') = tr(E^2 B') = tr(E^2 C') = 1/4.
Proof of the equivalence used: for a in A, ||E g_a||^2 = ||(B'+C'-1/2) w_a||^2 = <w_a|B'C'+C'B'|w_a> + ||w_a||^2/4,
so Lemma 1.1 <=> <w_a|B'C'+C'B'|w_a> = -2 c_a, which is the per-event identity in the (B,C) block basis.
Hence ideas (1), (2), (4) of the brief can only work together with POINTWISE data (zeros of overlaps on non-edges,
pointwise triangle-freeness). Any contradiction must use the zero pattern.

## 2026-12-23 entry 1: data on test realizations + derived facts (to be checked numerically before claiming)
explore1.py (pair blocks): H33 and all three blow-ups: every pair 8 blocks, kappa = 1/2, sigma = 0 (equality cases).
Certified (10,11,29): pair(10,11) k=1, 9 blocks, sigma=0.1217, sum(kappa-1/2)^2=0.1283; pair(10,29) sigma=0.1710;
pair(11,29) sigma=0.4518. (11,11,16): sigma(11,11)=0.329; (11,11,14): sigmas 0.343, 0.269, 0.288.
explore2.py: degrees in certified examples; 10-context of (10,11,29) has c in [0.096,0.104] (near 1/10).
Facts derived (d = 19, contexts (10,10,10)); status in later entries:
 F1 trace identities: tr E^3 + (3/2) tr E^2 = 3/4; sum_W e(2e-1)(e+2) = 3/2 (identity, so the round-1 "spectral slack" is trivial).
 F2 for unit w in A': ||E w||^2 <= 1/4 (since tr (E^2)_{A'A'} = 1/4 and E^2 >= 0).
 F3 d=19 independent sets: span(R cap B) and span(R cap C) are D-orthogonal in (psi, u_j, v_j) block coordinates.
 F4 sigma_XY = 0 forces the "aligned isosceles" configuration (third context = M^{XY} in the slack identity).
Dead ends: trace-level Frobenius identity ||Phi||_F^2 = 9 + 4 tr(A'EB'E); Schur-product PSD tricks; parameter counting
(expected dim > 0); zero-forcing (enumeration-like).

## 2026-12-23 entry 2: PROVED (any dimension) -- 3-path coupling lemma (second-order near-rigidity)
Statement (P1). Let x != x' be events of one context X, Y,Z the other contexts, delta = 1/9 - c. Put
  T_xx' := <g_x| Pi_Y Pi_Z + Pi_Z Pi_Y |g_x'>  (= sum over 3-paths x-y-z-x' and x-z-y-x' of overlap products).
Then |T_xx' - (9/4) s_x s_x'| <= (9/4) sqrt(delta_x delta_x').
Consequence (P1'): if x, x' are combinatorially uncoupled (no 3-path x-y-z-x' or x-z-y-x' with y in Y, z in Z; equivalently
N(x) u N(x') is independent in the Y-Z bipartite graph) then c_x + c_x' <= 1/9.
Corollary (P1''): if |X| = 10 and min(|Y|,|Z|) <= 11 (all 10-contexts of (10,10,10),(10,10,11),(10,10,12),(10,11,11)),
every two events of X are coupled: N(x) u N(x') is NOT independent in Gamma_YZ; quantitatively
Re T_xx' >= (9/4)(s_x s_x' - sqrt(delta_x delta_x')) > 0.
Proof. (F-1)(F-2) = E^2 - 1/4 + (9/4)P (use EP = 0, F = E + 3/2 + 3P/2). Compress to S_X: since Pi_X g = g,
<g_x|(F-1)(F-2)|g_x'> = <g_x|(Pi_Y+Pi_Z)^2 - (Pi_Y+Pi_Z)|g_x'> = T_xx'. So T_xx' = <Eg_x|Eg_x'> - delta_xx'/4 + (9/4)s_x s_x'.
Cauchy-Schwarz with Lemma 1.1 (||Eg||^2 = (9/4) delta) gives P1. If uncoupled, T_xx' = 0, so (9/4)s s' <= (9/4)sqrt(dd'),
i.e. c c' <= (1/9-c)(1/9-c'), i.e. c + c' <= 1/9 (P1'). For P1'': c_x + c_x' <= 1/9 leaves >= 8/9 for the other 8 events,
each <= 1/9, so all 8 are rigid; Theorem 3.1 (three rigid events force >= 12 events in each other context) contradicts
min(|Y|,|Z|) <= 11. Also for P1'': c + c' > 1/9 then gives s s' > sqrt(dd').
Checks (check_3path.py): bound holds on all 7 test realizations; equality (max(lhs-rhs) ~ 1e-15) on H33 and the
three blow-ups; strict (-0.009, -0.021, -0.015) on the certified ones; the blow-ups have 2 combinatorially uncoupled
pairs each, all with c + c' <= 1/9 as predicted; certified ones have none.
Remark: compare Cor 3.4(b) (first order, pairs without common neighbour). P1 is second order: the error is O(delta),
not O(sqrt(delta)), so 3-path couplings are within ~11% of (9/4) s s' when c ~ 1/10.
Generalization: for T subset X with all pairs uncoupled: c(T) <= 1/9 (PSD of (1/4)I - (9/4)s_T s_T^T).

## 2026-12-23 entry 3: second-order matrix identity, its exact content, and an honest overlap note
(a) PROVED identity (any dimension): with G = I + Y the Gram matrix of all events, p(t) = t (t - 3/2)^2,
    M := V* E^2 V = p(G) - (9/4) s s^T = I/4 - (3/4) Y + Y^3 - (9/4) s s^T   (no Y^2 term!).
    Proof: E = (F - 3/2)(1 - P) (as F psi = 3 psi), so E^2 = (F - 3/2)^2 - (9/4)P; g_x* F^k g_y = (G^{k+1})_xy;
    expand p(1+y) = (1+y)(y-1/2)^2 = y^3 - (3/4)y + 1/4. Diagonal: (Y^3)_xx = 0 (triangle-free), so M_xx = (9/4) delta_x
    (= Lemma 1.1). Since M is a function of G, M >= 0 carries NO information beyond G >= 0; all its information comes
    from the zero pattern of Y and Y^3. P1 (entry 2) is exactly the 2x2-minor consequence of M >= 0 on one context.
    The only other cubic without y^2 term that is >= 0 on spec(Y) in [-1,2] (up to cone generators) is
    (2-y)(1+y)^2 = -y^3 + 3y + 2, i.e. N := (3 - G) G^2 >= 0 with N_xx = 2 and N s = 0 (too weak: diagonal 2).
    Cross-context consequence: a in X, b in Y non-adjacent with (Y^3)_ab = 0 (no 3-walk) => c_a + c_b <= 1/9.
    check_cubic.py: ||M - Gram(E g)|| <= 1.8e-15, min eig M >= -4e-14, 2x2 bound max(|M_xy| - (9/4)sqrt(dd')) <= 1.6e-15
    on all 7 test realizations; no cross pairs without 3-walk occur in them (statement vacuous there).
(b) HONEST OVERLAP NOTE. P1' (uncoupled pair => c_x + c_x' <= 1/9) also follows from the contraction argument of
    Prop 3.14/3.13 (merge x, x' into one event of probability c_x + c_x'; the quotient is a GHZ realization, and
    Lemma 1.1 gives c <= 1/9 there). P1'' ("every two events of a 10-context are coupled") IS Prop 3.13's first bullet.
    So the genuinely new part of entry 2 is the QUANTITATIVE coupling P1: |T_xx' - (9/4) s_x s_x'| <= (9/4) sqrt(dd').
(c) best30_check.py: the near-miss support search/best30_support.json (30 events, 94 edges, degrees 6/7, triangle-free)
    has every within-context pair coupled (0 uncoupled pairs), so P1''/Prop 3.13 does not cut it.
(d) pg_explore.py (PG(2,3)-minus-triangle (10,10) near-miss, scratchpad/min30/pg1010_realization.json):
    max over maximal independent R of D(R) = ||P_{V_R} psi||^2 is 0.10367 > 1/10 both ambient and restricted to
    S_A + S_B (which is numerically 20-dimensional there, smallest Gram eigenvalue 0.0055, so not an exact d=19 pair).
    Conclusion: the single-event bound c_c <= D(N(c)) <= 1/9 cannot by itself contradict sum c = 1; the obstruction
    in that near miss is collective (third-context probabilities only 0.007-0.024). DEAD END for "D(R) < 1/10".
(e) Bessel deficiencies (bessel.py): beta_x = 1 - ||Pi_Y g_x||^2 - ||Pi_Z g_x||^2 in [0.25, 1/3] on H33, [0.09,1/3] on
    the blow-ups, [0.22, 0.88] on the certified examples; never 0. Identity: the residual r_x = (1 - P_{N(x)}) g_x has
    <r_x|psi> = -s_x (because sum_{y in N_Y(x)} G_xy s_y = s_x for each other context Y); Cauchy-Schwarz on the three
    orthogonal pieces of g_x gives back exactly the sector bound of Thm 3.17 (known; not new).
(f) Exploratory only (no conclusion): tracenorm_pm1.py, local search for max trace norm of 10x10 sign matrices (31.11).
