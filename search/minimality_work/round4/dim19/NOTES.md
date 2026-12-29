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

## entry 9 (11:31): Hall-tight sets and d = 19 consequences of a degree-one event [PROVED; checks check_blocks.py]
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

## entry 10 (11:35): counting corollary, global identity, dead ends [PROVED / checked]
COROLLARY DEG1-COUNT [PROVED, any d]. A context X contains at most floor(25(|X|-9)/16) events of cross degree one
(an event with exactly one neighbour in some other context). In particular a 10-event context has at most ONE such
event, an 11-event context at most three. Proof: such an event has u = 1 - 9c >= 16/25 (entry 7) and
sum_X u = |X| - 9 (sum_X c = 1, Lemma 1.1 for each event). For |X| = 10: two of them would give sum u >= 32/25 > 1.
(Already true with round-3's bound 1/24: u >= 5/8.) Hence in (10,10,10) at most three cross-degree-one events in all,
at most one per context, and a context with one has all its other nine events near-rigid (entry 9 (iv)).
GLOBAL IDENTITY [PROVED, any d; check_global.py]. For contexts A, B, C put D := Y_AC - Y_AB Y_BC (A x C). Then
  I - Y_BC^* Y_BC = D^* (I - Y_AB Y_AB^*)^+ D + Gram(P_{(S_A+S_B)^perp} g_c)_{c in C},
and D = Y_AC on A-C edges, D = -Y_AB Y_BC on A-C non-edges (triangle-freeness: (Y_AB Y_BC)_ac = <g_a|Pi_B|g_c> has no
term on an edge). Proof: I - Y_BC^*Y_BC = Gram((1-Pi_B) g_c); D = V_A^*(1-Pi_B)V_C; I - Y_AB Y_AB^* = V_A^*(1-Pi_B)V_A;
(1-Pi_B)S_A = (1-Pi_B)(S_A + S_B), so for the part of (1-Pi_B)g_c inside (1-Pi_B)(S_A+S_B) the Gram is computed through
the frame (1-Pi_B)g_a (formula <x|y> = (V^*x)^*(V^*V)^+(V^*y)), and the remaining part is P_{(S_A+S_B)^perp} g_c
(orthogonal to S_B, so unchanged by 1-Pi_B). In d = 19 the last term vanishes (S_A + S_B = C^19): this is the exact
global form of round-3's O2 (its diagonal), and it is EXACTLY what fails for the twins of a (10,10,11) split (their
2x2 block of the last term is rank one and nonzero). Checked on all 21 realizations, all 6 orientations: err <= 4e-15.
DEAD ENDS found this session:
 * D_AB(w_a) = 0 at a degree-one event is automatic (it is Lemma 1.1 for a and b plus Pi_B g_a = (s_a/s_b) g_b, i.e.
   triangle-freeness at the edge a-b): no extra information. Degree-one events force u_a >= 16/25, i.e. exactly the
   near-rank-one regime where D_AB fails to be positive (round-3 entry 5); "D_AB > 0" is not a viable route.
 * Nullity theorem on Y_AB^{-1} = Y_AB^* + Fhat diag(0,(1-k^2)/k) Ehat^* (entries <ghat_b|g_a>, ghat_b = S_A-component
   of g_b along S_B^perp): the zero blocks it predicts are O1 in dual form (span N_A(c) inside span{ghat_b : b not in
   N_B(c)}), nothing new.
 * The composition T_CA T_BC T_AB = 1 of the graph maps (C' = graph of T_AB : A' -> B', etc.) is purely projective.
 * Quantitative Theorem 3.1 by Cauchy-Schwarz: |1 - 3 m_B(x)| <= sqrt(u_x m_B(x)/c_x) is far too weak to keep the
   1/36 integrality margin of Theorem 3.1's count (would need u ~ 1e-3 or less), even for the near-rigid events of
   entry 9 (iv) (average u <= 1/25).

## entry 11 (11:37): correction to entry 9 (v) and to the "what d = 19 uses" remark
The INEQUALITY u_x >= sum_j (2k_j+1)^2|<p_j|g_x>|^2 + (2k_j-1)^2|<m_j|g_x>|^2 holds in every dimension (B'+C' is
reduced by the block planes, sectors, cap and complement, on which B'+C'-1/2 has squared eigenvalues
(k_j +- 1/2)^2, 1/4, 9/4, 1/4); only the EQUALITY is d = 19. So entry 9 (v) (sum_{a' != a} ||P_span(p) g_a'||^2 <= 9c_a)
is not d = 19 specific, and 9c_a <= 9/25 is not small: near-alignment is NOT a perturbative statement (dead end
for a perturbative Theorem A1 at this strength). None of D1 (ii)-(v), Lemma H, DEG1, DEG1-COUNT fails for the
(10,10,11) splits (they are constraints, not contradictions); the only d = 19-exact ingredient isolated here is
the vanishing of the last term of the GLOBAL IDENTITY (entry 10), i.e. S_C inside S_A + S_B for all three
orientations, which fails exactly at the twin pair of a split.

## entry 12 (11:38): one more exact d = 19 fact at a degree-one event [PROVED, d = 19]
If a in A has N_B(a) = {b}, put U_A = span{g_a' : a' != a}, U_B = span{g_b' : b' != b}. Then U_A cap U_B = 0 and
C^19 = C g_a (+) U_A (+) U_B (direct sum, U_A + U_B = g_a^perp). Proof: g_a is orthogonal to U_A (orthonormal context)
and to U_B (N_B(a) = {b}), so U_A + U_B lies in the 18-dimensional g_a^perp; U_A cap U_B lies in S_A cap S_B = C psi,
and psi is not in U_A because <g_a|psi> = s_a != 0; so dim(U_A + U_B) = 18. QED
Consequence: every C-event decomposes uniquely g_c = <g_a|g_c> g_a + x_c + y_c (x_c in U_A, y_c in U_B), and for
c not in N_C(a) (in particular for c in N_C(b)) g_c lies in U_A (+) U_B. This FAILS in a (10,10,11) split in d = 20
(U_A + U_B is 18-dimensional inside the 19-dimensional g_a^perp; the twins have a component along the new direction),
so it is a genuinely d = 19 ingredient for a future degree-one exclusion. (Equivalent to Lemma H (H1) for r = 1 via
X' = Gram(A\a, B\b) invertible.)

## FINAL REPORT (round4/dim19, written 11:39 UTC; superseded by the version at the end if any)
Summary. No exclusion of d = 19 was obtained. Proved (all checked numerically where non-vacuous):
 C1 R3-DEG1+ [PROVED, any d]: an event x with N_Y(x) = {y} has <g_y|g_x> = s_x/s_y, c_x <= c_y (strict when
    S_X cap S_Y = C psi), c_x/(1-c_x) <= c_y(1-9c_y)/(1-3c_y)^2 <= 1/24 (so c_x <= 1/25, u_x >= 16/25), and
    c_x(1+3c_y) <= c_y(1-c_y). (entry 7, checks entry 8)
 C2 DEG1-COUNT [PROVED, any d]: a context X has at most floor(25(|X|-9)/16) events of cross degree one; a 10-event
    context at most one, an 11-event context at most three. (entry 10)
 C3 LEMMA H (Hall-tight sets) [PROVED, any pair with Y_XY square invertible and S_X cap S_Y = C psi; all pairs in
    d = 19]: R subset X, S = N_Y(R), |S| = |R| = r <= 9 => X[R,S], X[X\R, Y\S] invertible, m(R) < m(S), and every
    third-context event w has |N_X(w) cap R| + |N_Y(w) cap S| <= r, |N_X(w)\R| + |N_Y(w)\S| <= 10 - r. (entry 9)
 C4 D19-DEG1 [PROVED, d = 19]: a in A with N_B(a) = {b}: |N_A(b)| >= 2; C^19 = C g_a (+) span(A\a) (+) span(B\b)
    (direct); C-events adjacent to neither a nor b have p + q <= 9; sum_{a' != a} u_a' = 9c_a <= 9/25. (entries 9, 12)
 C5 BLOCK-L1 [PROVED, any d inequality, d = 19 equality]: u_x >= sum_j (2k_j+1)^2|<p_j|g_x>|^2 + (2k_j-1)^2|<m_j|g_x>|^2
    for the principal data of the other pair. (entries 9, 11)
 C6 GLOBAL IDENTITY [PROVED, any d]: I - Y_BC^*Y_BC = D^*(I - Y_AB Y_AB^*)^+ D + Gram(P_{(S_A+S_B)^perp} g_c),
    D = Y_AC - Y_AB Y_BC (= Y_AC on A-C edges, = -Y_AB Y_BC on non-edges). In d = 19 the last term is 0 for all six
    orientations; in a (10,10,11) split it is a nonzero rank-one block on the twins. (entry 10)
Open: cross-degree one in d = 19 (now: at most one per context, its context-mates near-rigid with total u <= 9/25,
the hyperplane decomposition C4); D_AB-positivity route is dead (degree one forces the near-rank-one regime).
Dead ends: entry 10 list + entry 11 (near-alignment from degree one is not perturbatively small).
Next ideas: (1) a second mechanism forcing u >= 9/25 on another event of the context of a degree-one event would
exclude degree one by C2's budget; candidates: events of N_A(b) (they share b with a), events whose C-neighbourhoods
meet N_C(a) heavily; (2) exploit C4's decomposition g_c = <g_a|g_c> g_a + x_c + y_c with the zero patterns
(c in N_C(b) lies in span(A\a) (+) span(B\b)); (3) off-diagonal entries of C6 for C-pairs with no common B-neighbour
(D-columns Delta_A^+-orthogonal) combined over all six orientations.

## entry 13 (11:42): synthetic d = 19 check of the linear algebra of C3/C4/entry 12 (check_hall19.py)
No test realization has a 10x10 pair or a cross-degree-one event, so the d = 19 linear algebra was checked on
synthetic two-context configurations in C^19 (random principal data k in (0.15, 0.9), random B-basis with positive
psi-overlaps, A-event a planted as g_a ~ (Pi_B|S_A)^{-1} g_b, the other nine A-events a random rephased orthonormal
basis of S_A minus g_a; no GHZ conditions). 5 trials: row a of Y_AB equals (s_a/s_b) e_b to 7e-16; c_a < c_b;
Y_AB[A\a, B\b] invertible (smallest singular value >= 0.19); rank(span(A\a) + span(B\b)) = 18 with g_a orthogonal to it
to 5e-16; singular values of Y_AB = {1, k_j} to 7e-16; rank(Y_AB^{-1} - Y_AB^*) = 9.

## entry 14 (11:46): degree one => E almost vanishes on an 8-dim subspace of A' (link to NT) [PROVED; idea]
CLAIM (any d, |A| = 10). If a in A has cross degree one, let U'_A := A' cap w_a^perp (8-dimensional, w_a = g_a - s_a psi).
Then U'_A is contained in span(A\a) and tr(P_{U'_A} E^2) <= sum_{a' != a} ||E g_a'||^2 = 9c_a/4 <= 9/100.
Proof: v in A', v perp w_a => <g_a|v> = s_a<psi|v> + <w_a|v> = 0, so v in S_A cap g_a^perp = span(A\a); E^2 >= 0 and
tr(P_span(A\a) E^2) = sum_{a' != a} ||E g_a'||^2 = sum_{a' != a} u_a'/4 = 9c_a/4 (entry 9 (iv)). QED
In d = 19 (BLOCK-L1 for the pair (B,C)): tr(P_{U'_A} P_span(p)) <= 9c_a and sum_j (2k_j - 1)^2 <m_j|P_{U'_A}|m_j> <= 9c_a
with sum_j <m_j|P_{U'_A}|m_j> >= 8 - 9c_a. At c_a = 0 this is exactly "E = 0 on an 8-dim subspace of A'", i.e.
U'_A inside span{m_j : k_j(B,C) = 1/2} = eight trine planes of (B,C) containing a line of A' -- the configuration
excluded by THEOREM NT (twoten, verified in round4/verify-twoten). So a ROBUST NT (tolerance 9c_a <= 9/25 in this
trace sense) would exclude cross-degree one. Tolerance 0.36 is not small; status of such a robust NT: open.
(In the exact case one still has to check NT's hypothesis p_j perp S_A; the unit vector of A' orthogonal to U'_A,
i.e. w_a/|w_a|, may have p-components, as in NT's tail.)

## FINAL REPORT v2 (11:50 UTC; supersedes the 11:39 version above)
Summary. No exclusion of d = 19. New proved facts concern cross-degree-one events and the exact d = 19 coupling of the
three overlap matrices:
 C1 R3-DEG1+ [PROVED, any d] (entry 7; checks entry 8): N_Y(x) = {y} => <g_y|g_x> = s_x/s_y, c_x <= c_y (strict if
    S_X cap S_Y = C psi), c_x/(1-c_x) <= c_y(1-9c_y)/(1-3c_y)^2 <= 1/24, so c_x <= 1/25, u_x >= 16/25;
    also c_x(1+3c_y) <= c_y(1-c_y).
 C2 DEG1-COUNT [PROVED, any d] (entry 10): at most floor(25(|X|-9)/16) cross-degree-one events in a context X: at most
    one in a 10-event context, three in an 11-event context.
 C3 LEMMA H [PROVED; any pair with square invertible Y_XY and S_X cap S_Y = C psi, so every pair in d = 19] (entry 9).
 C4 D19-DEG1 [PROVED, d = 19] (entries 9, 12, 13): N_B(a) = {b} => |N_A(b)| >= 2; C^19 = C g_a (+) span(A\a) (+) span(B\b);
    C-events adjacent to neither a nor b have p + q <= 9; sum_{a' != a} u_a' = 9c_a <= 9/25.
 C5 DEG1-E [PROVED, any d; d = 19 refinement] (entry 14): E almost vanishes on the 8-dim U'_A = A' cap w_a^perp:
    tr(P_{U'_A}E^2) <= 9c_a/4 <= 9/100; in d = 19 this is a trace-approximate version (tolerance 9c_a) of eight
    (B,C)-trine planes containing lines of A' (NT configuration); the limit c_a -> 0 would make the other nine A-events
    rigid (excluded by Cor 3.2). So degree one sits "between" two exactly excluded configurations; a robust NT or a
    robust Cor 3.2 with tolerance 9c_a <= 9/25 would exclude it.
 C6 BLOCK-L1 [PROVED; inequality any d, equality d = 19] (entries 9, 11).
 C7 GLOBAL IDENTITY [PROVED, any d] (entry 10): I - Y_BC^*Y_BC = D^*(I - Y_AB Y_AB^*)^+ D + Gram(P_{(S_A+S_B)^perp} g_c),
    D = Y_AC - Y_AB Y_BC Hadamard-split (Y_AC on A-C edges, -Y_AB Y_BC on non-edges); last term = 0 in d = 19, nonzero
    rank-one twin block in a (10,10,11) split.
Dead ends: entries 10, 11 (D_AB route; nullity theorem = dual O1; graph-map composition; Cauchy-Schwarz quantitative
Theorem 3.1; near-alignment not perturbative).
Next ideas: robust NT / robust Cor 3.2 at tolerance 9c_a; a second mechanism forcing u >= 9/25 in the context of a
degree-one event (C2 budget); C4's decomposition with zero patterns; off-diagonal C7 over six orientations.

## entry 15 (11:45): last check of an extra route (dead end) and close
Tried: near-rigid errors for the nine context-mates of a degree-one event in the pair-intersection masses
mu_{a'a''} = sum_{b' ~ a', a''} c_b' (Theorem 3.1 step 2). With X[A\a, :] = 3 s s^T o Adj + 2 eps (Frobenius^2 of eps
<= 9c_a/4 by Lemma 3.3 summed over a' != a), the linear error in (X X^*)_{a'a''} is ~ 0.3 sqrt(u) ~ 0.06 against the
main term 9 s s mu ~ 1/12: relative error ~ 70%, so Theorem 3.1's 1/36 integrality margin is out of reach (consistent
with twoten's dead end (a)). Session closed; final report = FINAL REPORT v2 above (claims C1-C7 + conjecture
CONJ-DEG1-19: no cross-degree-one event in d = 19).
