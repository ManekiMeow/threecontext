# round4/dim19 NOTES (running log; continues round3/dim19/NOTES.md entries 0-5)

Direction: DIMENSION 19 BY POINTWISE LINEAR ALGEBRA (continuation). Target: no (10,10,10) realization in d = 19.
Deadline 12:15 UTC. Started 11:16 UTC. Read CONTEXT2/3/4, round3/dim19 NOTES (entries 0-5), round2/dim19 NOTES,
exclusions/03 (Thm 3.7-3.10), exclusions/07 (Lemma 3.11, Prop 3.12).

## entry 6: setup and plan
Threads chosen (time budget ~55 min): (1) degree-one events: re-derive and sharpen DEG1 (R3-DEG1), then look for
d = 19 consequences; (2)/(3) exact principal-coordinate form of the A-B / A-C / B-C overlap data
(O = Ehat D_K Fhat^*, Z = O_AC O_CB = Ehat D_W Fhat^*, Hadamard O o Z = 0).

## entry 7 (11:27): R3-DEG1 re-derived and sharpened [PROVED, any d]
Statement. Let x in X have exactly one neighbour y in another context Y (N_Y(x) = {y}); all events positive. Then
 (a) <g_y|g_x> = s_x/s_y, so c_x < c_y (strict: equality would give g_x = g_y in S_X cap S_Y, but g_x is
     orthogonal to the other X-events while psi is not... more simply |<g_y|g_x>| = 1 forces g_x = g_y, then
     y's X-neighbourhood is {x} and c_x = c_y; this is excluded whenever S_X cap S_Y = C psi, i.e. in all open
     partitions (Cor 3.62); in general we only claim c_x <= c_y);
 (b) c_x/(1 - c_x) <= f(c_y) := c_y(1 - 9c_y)/(1 - 3c_y)^2 <= 1/24, hence c_x <= 1/25 and u_x = 1 - 9c_x >= 16/25;
 (c) also c_x (1 + 3c_y) <= c_y (1 - c_y).
Proof. Pi_Y g_x = sum_{y' in N_Y(x)} <g_y'|g_x> g_y' = <g_y|g_x> g_y; psi in S_Y gives s_x = <psi|g_x> =
<psi|Pi_Y g_x> = <g_y|g_x> s_y. This is (a) (|<g_y|g_x>| <= 1).
Edge formula: <g_x|F|g_y> = <g_x|g_y> + <g_x|g_y> + <g_x|Pi_Z|g_y>, and <g_x|Pi_Z|g_y> = sum_z <g_x|g_z><g_z|g_y> = 0
(a common Z-neighbour of the adjacent x, y would be a triangle). With F = E + 3/2 + (3/2)P:
<g_x|E|g_y> = (1/2)<g_x|g_y> - (3/2)s_x s_y = (s_x/(2 s_y))(1 - 3c_y) > 0.
Write w = g - s psi; E psi = 0 and E Hermitian give <g_x|E|g_y> = <w_x|E w_y>. Cauchy-Schwarz with
||w_x||^2 = 1 - c_x and ||E w_y||^2 = ||E g_y||^2 = (1 - 9c_y)/4 (Lemma 1.1):
  (c_x/c_y)(1 - 3c_y)^2 <= (1 - c_x)(1 - 9c_y),  i.e. (b) first inequality.
Max of f on (0, 1/9]: with t = 3c, d/dt [t(1-3t)/(1-t)^2] = (1 - 5t)/(1-t)^3, so max at c = 1/15, f = 1/24.
Then c_x/(1-c_x) <= 1/24 gives c_x <= 1/25. For (c) use instead |<E w_x|w_y>| <= ||E w_x|| ||w_y||:
(c_x/c_y)(1-3c_y)^2 <= (1-9c_x)(1-c_y), i.e. c_x[(1-3c_y)^2 + 9c_y(1-c_y)] <= c_y(1-c_y), and
(1-3c)^2 + 9c(1-c) = 1 + 3c. QED
Generic form used for the checks (every edge x~y, any degrees): |<g_x|g_y> - 3 s_x s_y| <= sqrt(1-c_x) sqrt(1-9c_y).
Remark (d = 19 relevance). (b) gives u_x >= 16/25 for a degree-one event, so lambda_max(Omega_X) >= 16/25
(Omega_X = sum (2Eg)(2Eg)^*, trace 1): degree-one events live exactly in the near-rank-one regime where round-3
entry 5 found D_AB not positive definite; this explains why subspace-level positivity of D_AB cannot work.

## entry 8 (11:40): checks of entry 7 (check_deg1.py)
On all 21 test realizations of round3/verify-d20/rlz.py (7 base, 10 extra = blow-ups incl. complex and of the
certified ones + degenerate, 4 splits; rephased with fix_phases): the edge formula <g_x|E|g_y> = <g_x|g_y>/2 -
(3/2)s_x s_y holds on every edge (err <= 1.9e-15) and the generic edge inequality
|<g_x|g_y> - 3 s_x s_y| <= sqrt(1-c_x) sqrt(1-9c_y) (both orientations; DEG1 is its case <g_x|g_y> = s_x/s_y)
holds everywhere (max lhs-rhs = +1.2e-15, i.e. equality up to rounding, on H33/blow-ups/splits where the rigid
events have 1-9c = 0; strict, <= -0.13, on the certified examples). No example has a positive event of cross
degree 1 (min cross degree 2; the degenerate ones have a probability-0 event of degree 0, outside the hypotheses),
so entry 7 itself is vacuous on the examples; only its ingredients are tested.

## entry 9 (11:36): Hall-tight sets and d = 19 consequences of a degree-one event [PROVED; checks check_blocks.py]
Notation: X = Y_AB (10x10, X_ab = <g_a|g_b>), m(.) = probability mass, contexts of a (10,10,10) realization in d = 19.
Facts used: X = Ehat diag(1,K) Fhat^* with Ehat, Fhat unitary, first columns s_A, s_B, K = diag(k_1..k_9), 0 < k_j < 1
(S_A cap S_B = C psi, nine blocks: Cor 3.62 / Thm 1.6 + 3.53); hence X is invertible, ||X|| = 1, and the singular
value 1 is simple with right/left singular vectors s_B, s_A (X s_B = s_A).
LEMMA H (Hall-tight sets, d = 19). Let R subset A, S = N_B(R), |S| = |R| = r, 1 <= r <= 9. Then
 (H1) X[R,S] and X[A\R, B\S] are invertible;
 (H2) m(R) < m(S);
 (H3) every C-event w satisfies |N_A(w) cap R| + |N_B(w) cap S| <= r and |N_A(w)\R| + |N_B(w)\S| <= 10 - r
      (two halves of O1 = Thm 3.19's bound p_w + q_w <= 10).
Proof. X[R, B\S] = 0 by definition of S, so after permuting X = [[X_RS, 0], [*, X']] and det X = det X_RS det X' != 0
(H1). Rows R of X s_B = s_A read X_RS s_S = s_R, so m(R) = ||s_R||^2 <= ||X||^2 ||s_S||^2 = m(S); if equality held, the
vector x = s_B 1_S would satisfy ||X x|| >= ||s_R|| = ||x||, so x would be a top right singular vector, x in C s_B,
impossible since x vanishes on B\S != {} and s_B > 0 (H2). For w in C, X[N_A(w), N_B(w)] = 0 (triangle-free); its
parts inside X_RS and X' are zero blocks of invertible r x r and (10-r) x (10-r) matrices, and a p x q zero block in
an invertible n x n matrix needs p + q <= n (its p rows live in n - q columns) (H3). QED
(The inequality m(R) <= m(N_B(R)) holds for every R, every pair, every d: rows R of X s_B = s_A and ||X|| <= 1.)
COROLLARY D1 (degree-one event in d = 19). Let a in A with N_B(a) = {b}. Then
 (i) (entry 7) <g_b|g_a> = s_a/s_b, c_a < c_b, c_a/(1-c_a) <= c_b(1-9c_b)/(1-3c_b)^2, c_a <= 1/25;
 (ii) |N_A(b)| >= 2: else the row identity s_b = sum_{a' in N_A(b)} <g_a'|g_b> s_a' gives c_b = c_a;
 (iii) X[A\a, B\b] is invertible and every C-event adjacent to neither a nor b has p_w + q_w <= 9 (Lemma H, r = 1);
 (iv) the nine other A-events are near-rigid: sum_{a' != a} u_a' = 1 - u_a = 9c_a <= 9/25 (GF: sum_A u = 1), so their
      average u is c_a <= 1/25 (compare: all u in [0.064, 0.136] in the certified (10,11,29), CONTEXT3);
 (v) near-alignment: with (k_j, p_j, m_j) the principal data of (B,C), every x in A has the exact d = 19 identity
      u_x = sum_j (2k_j+1)^2 |<p_j|g_x>|^2 + (2k_j-1)^2 |<m_j|g_x>|^2   (E g_x = (B'+C'-1/2) w_x, B'(+)C' = psi^perp),
      so sum_{a' != a} sum_j |<p_j|g_a'>|^2 <= 9c_a <= 9/25: the 9-dimensional span of A\{a} is within trace-distance
      9/25 of M^BC = span(psi, m_1..m_9), the aligned position (sigma_BC = 0), where round-3 Theorem A1 forbids
      cross-degree one.
Checks (check_blocks.py, all 21 realizations): (A) the any-d inequality u_x >= sum_j (2k_j+1)^2|pi_j|^2 + (2k_j-1)^2|mu_j|^2
(equality iff no sectors/cap/complement, as in d = 19) holds (max rhs - u = +4.9e-15), and E g_x = (Y'+Z'-1/2) w_x to
3e-14; (B) m(R) - m(N(R)) < 0 for all |R| <= 2 in all positive realizations (max -0.075), = 0 only for the
probability-0 events of the degenerate ones.
What d = 19 uses here: (iii) needs X square invertible (holds also for the (A,B) pair of a (10,10,11) split in d = 20,
so (iii) alone cannot be a contradiction); (v) needs B' (+) C' = psi^perp, which FAILS in the splits (the new
direction e is outside S_B + S_C... for the (A,B)-pair split of C it fails for the pairs (A,C), (B,C)).
