# Referee report: round-4 direction dim19 (verify-dim19)

Started 11:44 UTC, deadline 13:40 UTC. Claims under review (from the attack agent's structured result):
R3-DEG1, DEG1-COUNT, HALL-H, D19-DEG1, DEG1-E, BLOCK-L1, GLOBAL-ID (proved); CONJ-DEG1-19 (conjecture, not refereed
except for the cited evidence). Verdicts are appended as they are reached.

## Setup (11:50)
Read CONTEXT2/3/4, exclusions/13 (complete), exclusions/01 (Lemma 1.1), 02 (Cor 1.5, Thm 1.6), 03 (Cor 3.2, Lemma 3.5),
round3/dim19/NOTES.md (O1, O2, A1), round4/dim19/NOTES.md (entries 6-15, FINAL REPORT v2). Reran the four attack
scripts (check_deg1.py, check_blocks.py, check_global.py, check_hall19.py): all outputs reproduce the numbers quoted.
Note: check_global.py computes all six orderings but PRINTS only the first three (012, 021, 102); rechecked all six
below (ref_global.py). Referee scripts: ref_deg1.py, ref_blocks.py, ref_global.py, ref_hall.py in this folder.

## R3-DEG1 -- verdict: FIXABLE-GAP (minor; mathematics (a)-(c) correct)
Re-derived every step. (a) Pi_Y g_x = <g_y|g_x> g_y (non-neighbours orthogonal), s_x = <psi|Pi_Y g_x> = <g_y|g_x> s_y.
(b) edge formula: <g_x|Pi_Z|g_y> = sum_z <g_x|g_z><g_z|g_y> = 0 (a common Z-neighbour of the adjacent x,y is a
triangle; x~y because <g_x|g_y> = s_x/s_y != 0), so <g_x|E|g_y> = (1/2)<g_x|g_y> - (3/2)s_x s_y = (s_x/2s_y)(1-3c_y);
<g_x|E|g_y> = <w_x|E w_y> (E psi = 0); ||w_x||^2 = 1-c_x; ||E w_y||^2 = (1-9c_y)/4 (Lemma 1.1, exclusions/01, valid for
every event). CS gives (c_x/c_y)(1-3c_y)^2 <= (1-c_x)(1-9c_y). sympy: f'(c) = 0 only at c = 1/15, f(1/15) = 1/24,
f(1/9) = 0 (so max on (0,1/9] is 1/24); c/(1-c) = 1/24 at c = 1/25. (c) CS the other way round:
c_x(1-3c_y)^2 <= c_y(1-c_y)(1-9c_x), and (1-3c)^2 + 9c(1-c) = 1+3c (sympy). All correct.
GAP (only in the strictness gloss of (a)): "strictly whenever S_X cap S_Y = C psi (in particular in all open
partitions ...)" -- S_X cap S_Y = C psi is NOT true for every pair of every open partition: in (10,11,11),
dim(S_B cap S_C) <= 2, and = 2 in d = 20 (Cor 3.56(4)); Cor 3.62 only covers pairs with a 10-event context.
FIX: strictness needs no hypothesis on S_X cap S_Y. If c_x = c_y then |<g_y|g_x>| = 1, so g_x = g_y (the overlap
s_x/s_y is real positive). Then every z in Z is adjacent to x iff to y, and x~y, so x has no Z-neighbour (triangle),
whence s_x = sum_z <g_x|g_z> s_z = 0, contradicting c_x > 0. CORRECTED (a): "<g_y|g_x> = s_x/s_y, hence c_x < c_y
(strict, in every realization with all events positive)". (b), (c) unchanged.
Numerics (ref_deg1.py, all 21 realizations of rlz.py incl. 3 degenerate and 4 splits, 5572 directed edges): edge
formula err <= 1.9e-15; both CS forms |<g_x|g_y> - 3s_xs_y| <= sqrt(1-c_x)sqrt(1-9c_y) and <= sqrt(1-9c_x)sqrt(1-c_y)
hold (max lhs-rhs +1.2e-15 = equality at rigid events of H33-type realizations, <= -0.13 on the certified ones).
No realization has a positive event of cross degree one, so the statement itself is vacuous on the examples.

## DEG1-COUNT -- verdict: CORRECT
sum_{x in X} u_x = |X| - 9 sum_X c_x = |X| - 9 (sum_X c_x = ||psi||^2 = 1, psi in S_X), u >= 0 for all events
(Lemma 1.1) and u >= 16/25 for each cross-degree-one event (R3-DEG1(b); needs the event and its unique neighbour
positive). So n <= 25(|X|-9)/16: 25/16 = 1.5625 -> 1 for |X| = 10; 50/16 = 3.125 -> 3 for |X| = 11; |X| = 9 -> 0
(consistent: all rigid). An event of degree one towards both other contexts is counted once, fine. The round-3 bound
1/24 (u >= 5/8 > 1/2) indeed already gives <= 1 for |X| = 10. Hypothesis "all events positive" is stated.

## HALL-H (Lemma H) -- verdict: CORRECT (revised at 11:58 from "fixable-gap", see REVISION at the end of this entry)
Re-derived. SVD: with ONBs (psi, u_j) of S_X and (psi, v_j) of S_Y (principal vectors, <u_j|v_l> = k_j delta_jl),
<g_x|g_y> = s_x s_y + sum_j conj(e_xj) k_j f_yj, so Y_XY = Ehat diag(1,K) Fhat^* with unitary Ehat, Fhat whose first
columns are s_X, s_Y. Under the stated hypotheses alone (|X| = |Y| = 10, Y_XY invertible, S_X cap S_Y = C psi) all nine
cosines lie in (0,1): invertible <=> no cosine 0 (no sector), intersection C psi <=> no cosine 1 (no cap). For d = 19
the hypotheses hold for every pair: Thm 1.6 (exclusions/02; d = 19 => 30 positive events, (10,10,10)), Cor 3.56(3)
(intersections C psi), Cor 3.62 (nine blocks, no sector on the 10-side, here both sides). X s_Y = s_X:
(X s_Y)_x = <g_x|Pi_Y psi> = s_x. ||X|| <= 1 (V_X^* V_Y with isometries).
(H1) X[R, Y\S] = 0 by definition of S; block-triangular, det X = det X_RS det X'. Correct.
(H2) rows R: X_RS s_S = s_R, so m(R) <= ||X_RS||^2 m(S) <= m(S) (any R, any pair, any d: correct). Strictness:
equality makes x = s_Y 1_S satisfy ||Xx|| = ||x||, so X^*X x = x (I - X^*X >= 0), and the eigenspace of X^*X for 1 is
C s_Y because the multiplicity of singular value 1 equals dim(S_X cap S_Y) = 1. Then x in C s_Y, impossible IF some
y in Y\S has s_y > 0. The proof uses "s_Y > 0", but the statement of Lemma H does not list positivity. Without it (H2)
is false: take a probability-0 event x0 in X and y0 in Y with Pi_X g_y0 proportional to g_x0 (both orthogonal to psi);
R = X\x0 has m(R) = 1 and S = N_Y(R) is contained in Y\y0, so m(R) = m(S) = 1. FIX/CORRECTED STATEMENT: add "all
events of positive probability" (as in R3-DEG1); (H1), (H3) and the general inequality m(R) <= m(N_Y(R)) need no
positivity. In d = 19 positivity is automatic (Thm 1.6), so the d = 19 use is unaffected.
(H3) X[N_X(w), N_Y(w)] = 0 for w in Z (triangle-free); its parts in X_RS and in X' are p x q zero blocks of invertible
n x n matrices; p linearly independent rows supported on n - q columns => p + q <= n. Correct. (This is O1 of round-3
dim19 split into two halves.)
Numerics (ref_hall.py): Part 1, all 21 realizations, all ordered pairs, all |R| <= 3: max m(R) - m(N(R)) = +1.4e-16
(the general inequality; exact equalities occur only in pairs with dim(S_X cap S_Y) >= 2, e.g. H33's (12,12) pairs,
consistent with the need for a simple singular value 1); in pairs with k = 1, positive events, N != Y: <= -0.0745.
Part 2, 40 synthetic d = 19 pairs with PLANTED Hall-tight sets r = 1..5 (R-vectors = (Pi_B|S_A)^{-1} span g_S):
N_Y(R) = S exactly, X_RS and X' invertible (smallest sv >= 0.065), m(R) < m(S), sv(X) = {1, k_j} to 1.7e-15.
Part 3: generic n x n matrices with a p x q zero block are singular exactly when p + q > n (n <= 8, 0 mismatches).
REVISION (11:58): the missing positivity is AUTOMATIC for two 10-event contexts of a GHZ realization, so the statement
is correct as written. If X had an event of probability 0 it would have exactly 9 positive events (>= 9 by Lemma 1.1),
and Theorem 1.2 (exclusions/01) would force >= 12 positive events in Y, but |Y| = 10; likewise for Y. So s_X, s_Y > 0
entrywise. My counterexample above only refutes the pure linear-algebra version (two arbitrary orthonormal bases), which
is not what is claimed. Recommended edit (not a gap in the mathematics): in the proof of (H2) replace "while s_Y > 0" by
"while s_Y > 0 (all events of X and Y are positive: a 10-event context with a probability-0 event would force >= 12
events in the other contexts, Theorem 1.2)".

## D19-DEG1 -- verdict: CORRECT
(i) row identity s_b = sum_{a' in N_A(b)} <g_b|g_a'> s_a' (psi in S_A). If N_A(b) = {a}: s_b = (s_a/s_b) s_a (R3-DEG1(a)
gives the real overlap s_a/s_b), c_b = c_a, contradicting the strict c_a < c_b (strictness holds unconditionally,
see R3-DEG1 fix; in d = 19 also via S_A cap S_B = C psi). Correct.
(ii) g_a perp U_A (orthonormality) and g_a perp U_B (N_B(a) = {b}); U_A cap U_B in S_A cap S_B = C psi; psi not in U_A
(<g_a|psi> = s_a != 0); dim(U_A + U_B) = 18 = dim g_a^perp in C^19. Unique decomposition g_c = <g_a|g_c> g_a + x_c + y_c
(the g_a-coefficient is the orthogonal one since g_a perp U_A + U_B); <g_a|g_c> = 0 off N_C(a). Correct.
(iii) Lemma H with R = {a}, S = {b}; positivity holds in d = 19. Correct. (iv) sum_A u = 1, u_a = 1 - 9c_a, c_a <= 1/25.
Correct. Split remark: in a C-split (d = 20) A, B, S_A, S_B are unchanged, so U_A + U_B (18-dim) is a hyperplane of the
19-dim g_a^perp and (ii) fails; (i), (iii), (iv) survive. Correct.
Numerics (ref_hall.py Part 2, r = 1 trials, planted degree-one event): row a of Y_AB = (s_a/s_b) e_b to 1.3e-15,
rank(U_A + U_B) = 18, |<g_a|U_A + U_B>| <= 2e-15, c_a < c_b, Y_AB[A\a,B\b] invertible, |N_A(b)| = 10.
Note (summary only, not a claim): the attack summary's sentence "C1-C6 do not fail for splits" contradicts
D19-DEG1's own statement that (ii) fails in a split (and the equality case of BLOCK-L1 fails for the twins of a
split in the orderings where the split context is the third); written before entry 12 was added.

## DEG1-E -- verdict: CORRECT
dim A' = 9, w_a in A' nonzero (c_a < 1) => dim U'_A = 8; v in U'_A => <g_a|v> = s_a<psi|v> + <w_a|v> = 0 => v in
S_A cap g_a^perp = span(A\a). P_U' <= P_span(A\a) and E^2 >= 0 => tr(P_U' E^2) <= tr(P_span(A\a) E^2) = 9c_a/4 (only
|A| = 10 and Lemma 1.1); c_a <= 1/25 needs R3-DEG1 (positivity). For v in A' (subset of W): E v = (B'+C'-1/2) v, and in
d = 19 W = (+)_j span(p_j, m_j) (nine (B,C)-blocks, Cor 3.62), so 4||Ev||^2 = sum_j (2k_j+1)^2|<p_j|v>|^2 +
(2k_j-1)^2|<m_j|v>|^2; sum over an ONB of U'_A; (2k+1)^2 >= 1; tr(P_U' P_W) = 8. All three inequalities correct (the
first two hold in every d, since only the inequality direction of BLOCK-L1 is used; only the third is d = 19).
The interpretation paragraph is heuristic (c_a = 0 is outside the hypotheses; NT's extra hypothesis p_j perp S_A is
flagged by the author), not a claim.
Optional sharpening found by the referee (proved, checked): span(A\a) = U'_A (+) C(psi - s_a g_a) orthogonally and
E(psi - s_a g_a) = -s_a E g_a, so EXACTLY tr(P_U' E^2) = 9c_a/4 - c_a u_a/(4(1-c_a)); for a degree-one event
(u_a >= 16/25, c_a <= 1/25) this gives tr(P_U' E^2) <= (25/12) c_a <= 1/12 (instead of 9c_a/4 <= 9/100).
Numerics (ref_blocks.py, ref_deg1E_exact.py; all 90 events of 10-event contexts in the 21 realizations): dim U' = 8,
U' inside span(A\a) (err 4e-15), tr(P_span(A\a)E^2) = 9c_a/4 (err 2.3e-15), tr(P_U'E^2) <= 9c_a/4 (max +2.3e-15,
attained at rigid a), block sum <= 4 tr(P_U'E^2) (max -0.23), exact formula above to 2.6e-15.

## BLOCK-L1 -- verdict: FIXABLE-GAP (statement correct; one inference in the proof needs a citation)
Re-derived: on W, E = X'+Y'+Z'-3/2, E g_x = E w_x = (Y'+Z'-1/2) w_x (X' w_x = w_x). Two-subspace decomposition of
(Y',Z'): Y'+Z' = u u^* + v v^* on block j with eigenvectors p_j, m_j (eigenvalues 1 +- k_j; checked), 1 on the two
sectors, 2 on the cap, 0 on the joint complement; <p_j|psi> = <m_j|psi> = 0. So 4||E g_x||^2 = blocks + ||P_sec w||^2
+ 9||P_cap w||^2 + ||P_rest w||^2 and Lemma 1.1 gives the inequality with the stated equality condition. Summing over
a 10-event context: 4 tr(E^2 Pi_X) = sum u = 1 and E psi = 0 => 4 tr(E^2 X') = 1. Consistency: in d = 19 the summed
equality reproduces CONTEXT2 item 8 (sum (k-1/2)^2 + sum k[(1-k)mu + (1+k)pi] = 1/4) using sum pi = sum mu.
GAP: the proof says "In d = 19, Y' (+) Z' = W (dimensions 9 + 9 = 18 with Y' cap Z' = 0), so there are no sectors, cap
or complement." The dimension count excludes cap and complement but NOT sectors: with b blocks one can have sectors of
dimension 9 - b on both sides and still Y' (+) Z' = W. FIX: no sectors because every pair of a d = 19 realization has
exactly nine blocks (Cor 3.62, or Lemma 3.5 shape (ii) + Thm 3.7 of exclusions/03), which the statement already
assumes ("nine blocks"). Corrected proof sentence: "In d = 19 there is no cap or complement by the dimension count,
and no sector by Cor 3.62 (nine blocks for each pair of 10-event contexts)."
Numerics (ref_blocks.py, independent decomposition): the EXACT identity with all remainder terms holds for every pair
and every event of the third context in all 21 realizations (max err 7.2e-15; decomposition complete/orthonormal to
5.7e-15; realizations cover blocks + sectors + caps + complements, e.g. certified (10,11,29) has complements of dim
28); inequality max(blocks - u) = +4.9e-15.

## GLOBAL-ID -- verdict: CORRECT (two cosmetic precisions)
Re-derived: LHS = V_C^*(1-Pi_B)V_C; D = V_A^*(1-Pi_B)V_C; I - Y_AB Y_AB^* = F^*F with F = (1-Pi_B)V_A; ran F =
(1-Pi_B)S_A = (S_A+S_B) cap S_B^perp; (1-Pi_B)g_c = (1-Pi_B)P_{S_A+S_B} g_c + P_perp g_c, orthogonal, the first in ran F;
P_ranF = F(F^*F)^+F^* gives <P v|P v'> = (F^*v)^*(F^*F)^+(F^*v'), F^*(1-Pi_B)g_c = D[:,c]. Hadamard split: a nonzero
term <g_a|g_b><g_b|g_c> on an A-C edge is a triangle. d = 19: S_A + S_B = C^19 for all pairs, last term 0 in all six
orderings. Also checked: the diagonal implies round-3 O2 exactly as claimed: D_c lies in ran(F^*F), F^*F <= I gives
(F^*F)^+ >= I there, so ||D_c||^2 <= 1 - ||Pi_B g_c||^2, and ||D_c||^2 = ||Pi_A g_c||^2 + ||Pi_A Pi_B g_c||^2 (disjoint
supports) -- this is O2 with (X,Y) = (B,A). So "exact global form of O2" is accurate.
Precisions: (1) in a split of a C-event the perp term is nonzero only in the two orderings with the split context
LAST ((A,B,C), (B,A,C)); in the other four it vanishes (S_C contains e). (2) With Lemma 3.63's twins
a g_u + b e, -conj(b) g_u + conj(a) e and Gram_{cc'} = <P g_c|P g_c'>, the twin block is [[|b|^2, conj(ab)],
[ab, |a|^2]] (the claim writes b a for the (1,2) entry: conjugation convention); rank one, nonzero since a, b != 0.
Numerics (ref_global.py): identity in ALL six orderings of all 21 realizations, max err 4.2e-15 (attack script printed
only three orderings); Hadamard split max|(Y_AB Y_BC)_ac| on edges 1.3e-15; O2 consequence holds (max +7e-33,
equalities occur) with the norm split exact to 2.1e-15. Splits: perp-Gram rank 1 supported exactly on the twin pair, in
exactly the two orderings with the split context last (point split, line split, point-C + B-line split); rank 2 on the
two twin pairs of the double point split; explicit C-split of H33 with a = 0.6 and a = 0.3+0.4i: block diag
(|b|^2, |a|^2), |off-diagonal| = |ab|, det 0. H33, blow-ups and degenerate ones: perp term 0 in all six orderings.
