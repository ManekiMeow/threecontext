# Facts 1 to 7: the graph and probability facts that enter the model

Referee report, part "facts". Every statement of section B of conditions.txt except no. 8 (spectral bounds), with a complete proof.
All proofs were derived by the referee; the comparison with the authors' proofs and with the second set of proofs (inputs.md) is in section 13.
Scripts named here are in this directory. They use integers or fractions unless "numerical" is said.

Status: in progress (sections are added one after the other).

## 0. Setting and notation

psi is a unit vector in a real or complex Hilbert space. A **context** is a finite orthonormal set of vectors g_i ("events") whose span contains psi.
There are three contexts A, B, C. X, Y, Z denotes the three contexts in any order. P_X is the projection onto the span of X, so P_X psi = psi.

    s_i = <g_i|psi>,   p_i = |s_i|^2,   f_i = s_i g_i   (so f_i = P_{g_i} psi).

Hence the f_i of one context are pairwise orthogonal and sum to psi, and <psi|f_i> = <f_i|f_i> = p_i, sum_X p_i = 1.
For a set N of events of one context write p(N) = sum of the p_i and psi_N = sum of the f_i, i in N. Then |psi_N|^2 = <psi|psi_N> = p(N).

The **support graph** S joins two events of different contexts when they are not orthogonal. The paradox means that S has no triangle
(three pairwise non-orthogonal events of three different contexts). A **realization** is such a system (psi, A, B, C); the number of its events is n = |A|+|B|+|C|.
G denotes any graph on the same events that contains S, joins only events of different contexts and has no triangle. The model uses a maximal such G.
N_Y(i) is the set of neighbours of i in the context Y. Everything below is used in two forms only:

 (0.1) if i and j are not adjacent and lie in different contexts, <g_i|g_j> = 0;
 (0.2) if x in X and y in Y are adjacent, then <g_x|P_Z|g_y> = 0. Proof: it is the sum over z in Z of <g_x|g_z><g_z|g_y>, and a non-zero term would give a triangle.
       In the same way <P_Y g_x|P_Z g_x> = 0 for every x in X (sum over y, z of <g_x|g_y><g_y|g_z><g_z|g_x>).
 (0.3) if i and j have no common neighbour in Z, then <g_i|P_Z|g_j> = 0 (same sum).

Every event with p_i > 0 has a neighbour in each of the other contexts, already in S, because s_i = <g_i|P_Y psi> = sum over y of <g_i|g_y> s_y is not 0.

**Merging.** Let M be a set of at least two events of one context X with p(M) > 0. Replace the events of M by the single event g_M = psi_M/|psi_M|.
The new set is orthonormal, psi is still in its span (psi_M is a multiple of g_M) and |<g_M|psi>|^2 = p(M). g_M is orthogonal to every event to which all events of M are orthogonal.
So the result is a realization with |M|-1 events fewer, provided that the merged graph, in which M sees the union of the neighbourhoods, has no triangle.
A triangle M, y, z means y ~ z, y ~ i, z ~ j for some i, j in M; as S has no triangle, i is not j. So merging is allowed if and only if there is no path i - y - z - j
with y in Y, z in Z and different i, j in M.

**The operator E.** F = P_A + P_B + P_C and E = F - 3/2 - (3/2) |psi><psi|. E is self-adjoint and E psi = 3 psi - 3/2 psi - 3/2 psi = 0.

## 1. Entry (a): p <= 1/9

**Statement.** |E g_i|^2 = (1 - 9 p_i)/4 for every event i of every realization. So p_i <= 1/9, and p_i = 1/9 if and only if E g_i = 0, i.e.
F g_i = (3/2) g_i + (3/2) <psi|g_i> psi.

*Proof.* Let i be in X, g = g_i, u = P_Y g, w = P_Z g, s = <psi|g>. Then E g = u + w - g/2 - (3/2) s psi. By (0.2) <u|w> = 0. Moreover <g|u> = |u|^2, <g|w> = |w|^2,
<psi|u> = <psi|w> = s because psi lies in the spans of Y and Z. Expanding the square,

    |E g|^2 = |u|^2 + |w|^2 + 1/4 + (9/4)p - |u|^2 - |w|^2 - 3p - 3p + (3/2)p = 1/4 - (9/4) p.     QED

Remark. Written with f_i instead of g_i this is |V_i|^2 = |f_i|^2 for V_i = 2(P_Y + P_Z) f_i - f_i, because 2 E f_i = V_i - 3 p_i psi. Section 10 uses this form.

## 2. Entry (b): sizes of contexts

**Statement.** Let all p_i be positive. (b1) Every context has at least nine events, and nine only if all its events have p = 1/9.
(b2) If one context has exactly nine events, each of the two others has at least twelve. (b3) So a realization with at most 32 events has only contexts of ten or more
events (possible sizes: (10,10,10), (10,10,11), (10,10,12), (10,11,11)), there is no realization with fewer than 30 events, and 30 events mean three contexts of ten.

*Proof.* (b1) 1 = sum_X p_i <= |X|/9 by section 1.

(b2) Let |A| = 9. Then all p_a = 1/9, so E g_a = 0 for all a in A, hence E v = 0 for all v in span A. Choose phases with <psi|g_a> = 1/3.

*Every b in B has exactly three neighbours in A (in S).* Let a, b be non-orthogonal. In 0 = <g_b|E g_a> we have <g_b|P_A g_a> = <g_b|P_B g_a> = <g_b|g_a> and <g_b|P_C g_a> = 0 by (0.2). So
0 = 2<g_b|g_a> - (3/2)<g_b|g_a> - (3/2)<g_b|psi>/3, i.e. <g_b|g_a> = <g_b|psi>. If b has k neighbours in A, then <g_b|psi> = sum_a <g_b|g_a><g_a|psi> = (k/3) <g_b|psi>, and
<g_b|psi> is not 0. So k = 3.

*Any two events of A have a common neighbour in B.* Let v in span A be orthogonal to psi. E v = 0 reads P_B v + P_C v = v/2. From |P_C v|^2 = <v|P_C v> with P_C v = v/2 - P_B v:
|v|^2/4 - <v|P_B v> + <v|P_B v> = |v|^2/2 - <v|P_B v>, so <v|P_B v> = |v|^2/4. By polarization <v|P_B v'> = <v|v'>/4 for all such v, v'. Put g_a = psi/3 + v_a; for a not equal to a' we have
<v_a|v_a'> = -1/9 and <g_a|P_B|g_a'> = 1/9 - 1/36 = 1/12. This is not 0, so by (0.3) there is a common neighbour.

A has 36 pairs, each b is a common neighbour of exactly 3 of them, so |B| >= 12. The same proof holds for C.

(b3) A context of nine gives n >= 9+12+12 = 33. Otherwise all sizes are at least 10. QED

## 3. Entry (c): dimension

**Lemma (three projections).** Let P1, P2, P3 be orthogonal projections on a space of dimension m. Then rank P1 + rank P2 + rank P3 <= 2m + 8 Re tr(P1 P2 P3).
Equality holds if and only if the space is an orthogonal sum of common invariant subspaces of two kinds: planes in which the three projections have rank one and the lines form angles of 60 degrees
(then P1+P2+P3 = 3/2 and tr P1P2P3 = -1/8), and lines that lie in exactly two of the three ranges.

*Proof.* Put K = (P1P2 + P2P1)/2, so Re tr(P1P2P3) = tr(P3 K). For fixed P1, P2 the minimum of tr P3(8K-1) over all projections P3 is the sum of the negative eigenvalues of 8K-1.
P1 and P2 decompose the space into common eigenlines, with eigenvalues (b,c) in {0,1}^2, and planes in which both have rank one, with unit vectors e, e' and t = |<e|e'>| in (0,1).

* Line: 8K-1 = 8bc-1. The negative part is -1, -1, -1, 0 for (b,c) = (0,0), (1,0), (0,1), (1,1), and b+c-2 is -2, -1, -1, 0. So negative part >= b+c-2, with equality except for (0,0).
* Plane: tr K = t^2 and det K = -t^2(1-t^2)/4, so the eigenvalues of 8K-1 are 4t^2+4t-1 and 4t^2-4t-1 = (2t-1)^2-2. If only the second is negative, the negative part is (2t-1)^2-2 >= -2, with equality for t=1/2 only.
  If both are negative, it is their sum 8t^2-2 > -2. The rank count is 1+1-2*2 = -2.

Adding up, tr P3(8K-1) >= rank P1 + rank P2 - 2m, which is the claim. In the case of equality 8K-1 has no eigenvalue 0 (the values are -1, 7, -2, 2), so P3 must be its negative spectral projection. It respects the blocks:
it is 1 on lines (1,0), (0,1), 0 on lines (1,1), and in a plane with t = 1/2 it is the line of e - e' (for <e|e'> = 1/2), which forms 60 degrees with both. QED

**(c1) n <= 2d - 7** for every realization in a space of dimension d. *Proof.* On W = psi^perp (dimension d-1) put X' = P_X - |psi><psi|, a projection of rank |X|-1. Since P_X = |psi><psi| + X' and all X' kill psi,
tr(P_A P_B P_C) = 1 + tr(A'B'C'). The left side is the sum of <g_a|g_b><g_b|g_c><g_c|g_a> over all a, b, c, and is 0. So tr(A'B'C') = -1, and the Lemma gives n - 3 <= 2(d-1) - 8. QED

**(c2) 31 events of positive probability are impossible for d = 19.** *Proof.* n = 31 = 2*19-7 is the case of equality on W, dim W = 18. The trace -1 requires exactly eight planes, which take 16 dimensions.
Two lines are left. Let l_AB, l_AC, l_BC be the numbers of lines in the ranges of the two named projections; l_AB + l_AC + l_BC = 2 and |A| = 1 + 8 + l_AB + l_AC etc.
If the two lines belong to the same pair, the sizes are 11, 11, 9, contrary to (b2). So up to names l_AB = l_AC = 1, l_BC = 0, and |A| = 11, |B| = |C| = 10.
Let Q be the projection onto the two lines. F is 3 on psi, 3/2 on the planes and 2 on the lines, so E = Q/2.

*Overlaps between B and C.* Q commutes with P_B and P_C; Q g_b lies in the line of the pair AB and Q g_c in the line of AC, so <g_b|E|g_c> = 0. If b ~ c in S, then <g_b|P_A|g_c> = 0 and
0 = <g_b|E|g_c> = 2<g_b|g_c> - (3/2)<g_b|g_c> - (3/2)<g_b|psi><psi|g_c>, i.e. <g_b|g_c> = 3<g_b|psi><psi|g_c>. Inserting this in <psi|g_c> = sum_b <psi|g_b><g_b|g_c> gives p(N_B(c)) = 1/3 for every c in C.

*Weights in B.* The numbers 1/9 - p_b >= 0 have the sum 10/9 - 1 = 1/9. A set of k events of B with p = 1/3 has the partial sum k/9 - 1/3, which lies in [0,1/9]. So k = 3 and all three terms are 0, or k = 4 and the set contains
every b with p_b < 1/9. Let B0 be the set of all b with p_b < 1/9. Each N_B(c) contains B0 or is disjoint from it. So all events of B0 have the same neighbours in C. B0 has at least two elements, because a single term 1/9 - p_b is
smaller than 1/9.

*Merging B0.* There is no path b - c - a - b' or b - a - c - b' with b, b' in B0, c in C and a in A: c would be adjacent to both b and b', and a triangle would result. So B0 may be merged (section 0). The new context has at most nine events, hence exactly nine
by (b1), and by (b2) C has at least twelve events. But |C| = 10. QED

**(c3) Dimension 19 forces three contexts of ten events of positive probability.** Delete the events with p = 0 (section 4). Then n <= 31 by (c1), n is not 31 by (c2), n >= 30 by (b3). So n = 30, and the sizes are (10,10,10) by (b3).
For d <= 18, (c1) gives n <= 29, impossible by (b3). So every realization has d >= 19, and a realization with d = 19 has three contexts of ten events.

**(c4) H33 has a realization in dimension 20** (and in no smaller dimension, since 33 <= 2d-7). Let A be the nine points of the affine plane over the field with three elements, B and C two copies of its twelve lines.
In R^20 = R psi + (R^9 minus the constants) tensor R^2 + R^3 let e_0, e_1, e_2 be unit vectors of R^2 with pairwise inner products -1/2, let 1_T be the indicator of a line T, h_T = 1_T - (1/3)(1,...,1), u_a = the unit vector of a minus (1/9)(1,...,1), and let
r_0,...,r_3 in R^3 be the vertices of a regular tetrahedron (unit vectors with inner products -1/3), one for each class of parallel lines. Put

    g_a = psi/3 + u_a (x) e_0,     g_b = psi/sqrt(12) - (1/sqrt 3) h_T (x) e_1 + r/2,     g_c = psi/sqrt(12) - (1/sqrt 3) h_T (x) e_2 + r/2

for a point a, the line T of b or c, and the vector r of its class. With <h_T|h_T'> = |T cap T'| - 1 one finds: the three sets are orthonormal; sum_a g_a/3 = psi, and sum_b g_b/sqrt(12) = psi because each point lies on four lines and each class has three lines;
<g_a|g_b> = 1/sqrt(12) if a lies on T and 0 otherwise; <g_b|g_c> = 1/2 if T, T' are parallel and different, 0 otherwise. A triangle would need a point on two parallel lines. The 33 vectors span R^20. (Exact check: dim.py.) QED

## 4. Entry (d): positive probabilities and the completed graph

**Statement.** (d1) Deleting all events with p = 0 leaves a realization in the same space with the same psi. (d2) In a realization with three contexts of ten events every p_i is positive automatically.
(d3) S has a maximal triangle-free completion G, and every fact below holds for G.

*Proof.* (d1) psi = sum over X of f_i, and f_i = 0 when p_i = 0. A subgraph of a triangle-free graph is triangle-free. (d2) Otherwise (d1) gives a realization with positive probabilities and fewer than 30 events, contrary to (b3).
(d3) Add pairs of events of different contexts one by one as long as no triangle arises. The conditions (0.1), (0.2), (0.3) hold for G as they do for S: if i, j are not adjacent in G, they are not adjacent in S. For the single facts:

| fact | statement for G | why it follows |
|---|---|---|
| 1 | p <= 1/9 | does not mention the graph |
| 2 | paths between two events of a context | a path in S is a path in G |
| 3 | "no path in G" implies p_i+p_j < 8/45; "no common neighbour in G" implies 9p_i+p_j <= 1 | the hypothesis for G implies the hypothesis for S |
| 4 | "single neighbour in G" implies the bounds | an event has at least one neighbour in S, so it has the same single neighbour in S |
| 5 | degree caps | proved directly for G in section 6, from (0.1) and the absence of triangles in G |
| 6 | expansion | N_G(M) contains N_S(M) |
| 7 | maximality | a property of G itself |

So nothing is lost by the completion. QED

## 5. Entry (e): paths, no twins

**Statement.** Let all three contexts have ten events. For any two events i, j of a context X there is a path i - y - z - j with y in Y, z in Z, or a path i - z - y - j, in S and therefore in G. Consequently N_Y(i) and N_Y(j) are different sets, and so are
N_Z(i) and N_Z(j) (no twins). In a maximal G, a path i - y - z - j (first Y, then Z) exists if and only if N_Y(i) is not contained in N_Y(j).

*Proof.* If there is no path in either order, i and j may be merged (section 0). The result has a context of nine events and two contexts of ten, contrary to (b2).

Let i - y - z - j be a path. If y were adjacent to j, then j, y, z would be a triangle. So y is in N_Y(i) but not in N_Y(j); in the same way z is in N_Z(j) but not in N_Z(i). A path in the other order gives an element of N_Y(j) outside N_Y(i) and one of N_Z(i) outside N_Z(j).
In either case the two Y-neighbourhoods differ, and the two Z-neighbourhoods differ.

Conversely, in a maximal G let y be in N_Y(i) but not in N_Y(j). By maximality the non-adjacent events y and j have a common neighbour z in Z, and i - y - z - j is a path. QED

**Which minimality is used.** Only that no realization with 29 events exists, and this is proved in (b3); more directly, only (b2): a context of nine cannot have a partner of ten. It is not used, and need not be known, that 30 is attained.
The phrase "30 is the smallest possible number of events" in conditions.txt should read "no realization has fewer than 30 events". The argument also works for one pair of contexts and a third one of any size:
if |X| = 10 and |Y| <= 11, two events of X have different neighbourhoods in Y (merging two events with equal neighbourhoods in Y creates no triangle). This form is used in section 10.

## 6. Entry (f): degree caps

**Statement (3.17).** Let i be an event of X, x = p(N_Y(i)), y = p(N_Z(i)), z = 1-x-y (neighbourhoods in G). Then x, y, z > 0 and 1/p_i >= 1/x + 1/y + 1/z. Equivalently, for all real l, m, n with l+m+n = 1,

    p_i <= l^2 x + m^2 y + n^2 z.                                                                                                                   (6.1)

*Proof.* Let u and v be the sums of the f_j over N_Y(i) and N_Z(i), and w = psi - u - v. u and v are orthogonal because an event of N_Y(i) and one of N_Z(i) are not adjacent (no triangle in G). Hence |u|^2 = x, |v|^2 = y, <psi|u> = x, <psi|v> = y,
|w|^2 = 1-x-y = z, and w is orthogonal to u and v. By (0.1) <g_i|u> = <g_i|P_Y psi> = s_i, in the same way <g_i|v> = s_i, so <g_i|w> = -s_i. As s_i is not 0, none of the three vectors is 0. For l+m+n = 1 we get s_i = <g_i|lu+mv-nw>, and Cauchy-Schwarz gives (6.1).
The choice of l, m, n proportional to 1/x, 1/y, 1/z gives the first form. QED

**Masses of neighbourhoods.** If Y has ten events and i has a neighbours in Y, then (a-1)/9 <= x <= a/9: the upper bound is p <= 1/9, the lower one is the upper bound for the other 10-a events.
Since x+y < 1, the degrees a, b of an event in the two other contexts satisfy a, b >= 1 and (a-1)+(b-1) < 9, i.e. a+b <= 10.

**Table.** For fixed l, m, n the right side of (6.1) is linear in (x,y), so on the rectangle (a-1)/9 <= x <= a/9, (b-1)/9 <= y <= b/9 it is largest at a corner: x is at its upper end if l > n, at its lower end if l < n, arbitrary if l = n; the same for y with m and n.
The table gives weights (to be divided by the number in parentheses) and the resulting bound for 10 p_i. The order of a and b does not matter. Classes with a = 1 and b <= 8 use 10 p_i <= 2/5 of section 8 instead; the class (1,1) does not occur (section 11).

| degrees a, b | l : m : n | corner 9x, 9y | 10 p_i <= |
|---|---|---|---|
| 1, 2 to 8 | section 8 | | 2/5 |
| 1, 9 | 16 : 1 : 16 (/33) | 0 or 1, 8 | 80/297 |
| 2, 2 | 5 : 5 : 2 (/12) | 2, 2 | 25/27 |
| 2, 3 | 6 : 4 : 3 (/13) | 2, 3 | 40/39 |
| 2, 4 | 7 : 4 : 4 (/15) | 2, 3 or 4 | 28/27 |
| 2, 5 | 6 : 3 : 4 (/13) | 2, 4 | 40/39 |
| 2, 6 | 5 : 2 : 5 (/12) | 1 or 2, 5 | 25/27 |
| 2, 7 | 4 : 1 : 4 (/9) | 1 or 2, 6 | 20/27 |
| 2, 8 | 7 : 1 : 7 (/15) | 1 or 2, 7 | 14/27 |
| 3, 3 and 3, 4 and 4, 4 | 1 : 1 : 1 (/3) | any | 10/9 |
| 3, 5 | 8 : 5 : 8 (/21) | 2 or 3, 4 | 200/189 |
| 3, 6 | 5 : 2 : 5 (/12) | 2 or 3, 5 | 25/27 |
| 3, 7 | 3 : 1 : 6 (/10) | 2, 6 | 2/3 |
| 4, 5 | 4 : 3 : 6 (/13) | 3, 4 | 40/39 |
| 4, 6 | 5 : 3 : 15 (/23) | 3, 5 | 50/69 |
| 5, 5 | 1 : 1 : 4 (/6) | 4, 4 | 20/27 |

Example (3,7): l, m, n = 3/10, 1/10, 6/10; the corner is x = 2/9, y = 6/9, z = 1/9, and p_i <= (9*2 + 1*6 + 36*1)/900 = 60/900, so 10 p_i <= 2/3.
The bounds are the exact maxima of 1/(1/x+1/y+1/z) over the rectangles, so nothing better follows from 3.17 alone (caps.py). All numbers of the function cap in elem.py agree with the table. Check: captable.py (fractions).

**Refined caps** (d19.py, line 48). Let the degrees of i be (2,b), 2 <= b <= 5, and let j be one of its two neighbours in Y (the context with two neighbours). Then

    10 p_i <= c - k (10/9 - 10 p_j)   with   (b; c; k) = (2; 25/27; 7/48), (3; 40/39; 27/169), (4; 28/27; 11/75), (5; 40/39; 20/169).

*Proof.* Take l, m, n from the line (2,b) of the table. x = p_j + p_j' <= p_j + 1/9, where j' is the second neighbour. In (6.1) p_i <= n^2 + (l^2-n^2) x + (m^2-n^2) y the second term is at most (l^2-n^2)(2/9) - (l^2-n^2)(1/9 - p_j), because l > n, and the third one
is at most its value at the corner. So 10 p_i <= c - (l^2-n^2)(10/9 - 10 p_j), and l^2-n^2 = 21/144, 27/169, 33/225, 20/169. QED

**A counting consequence** (elem.py, line 81). Let i, j be two events of X with m >= 1 common neighbours in Y, and let u be the number of events of Z that are adjacent to neither. The Z-neighbourhoods of the m common neighbours are pairwise different (section 5), not empty, and contained in
these u events. So at least m - sum_{k>=3} binom(u,k) of the m events have one or two neighbours in Z, and then 10 p <= 28/27, i.e. 10 - 9(10 p) >= 2/3. For u = 1 they have a single neighbour, and 10 - 9(10 p) >= 10 - 18/5 = 32/5. The terms 10 - 9(10 p) of the other common neighbours are >= 0.

## 7. Entry (g): expansion for one and for nine events (3.82b)

**Statement.** In a realization with three contexts of ten events, M a set of s events of X: if s = 1, M has at least one neighbour in Y; if s = 9, at least nine; if s = 10, all ten.

*Proof.* s = 1: section 0. s = 9, M = X minus {x}: an event y of Y outside N_Y(M) has x as its only neighbour in X. Two such events would have the same neighbourhood {x} in X, contrary to section 5. So at most one event of Y is missing. s = 10: every y has a neighbour in X. QED

This is all that the model takes from 3.82(b), since section 10 gives more for 2 <= s <= 8. (Without section 10: |N_Y(M)| >= |M| for all M follows from p(M) = <psi_M|psi_N> <= sqrt(p(M) p(N)), N = N_Y(M), which gives p(M) <= p(N), and p(M) >= (s-1)/9, p(N) <= |N|/9. This yields |N| >= s-1; |N| = s-1
would force p = 1/9 for all events of N and of X minus M. The authors exclude this by a separate statement (no event of a (10,10,10) realization has p = 1/9). The argument above does not need it.)

## 8. Entry (h): events with a single neighbour

**Statement.** Let x in X have the single neighbour y in Y. Then
(h1) |<g_x|g_y>|^2 = p_x/p_y and p_x < p_y;
(h2) p_x <= phi(p_y) with phi(q) = q(1-9q)/(1-5q); this is at most 1/25;
(h3) 4 p_x + 9 p_y <= 1 and 625 p_x + 495 p_y <= 64;
(h4) a context of ten events has at most one event that has a single neighbour in some other context (in either of the two).

*Proof.* (h1) P_Y g_x = <g_y|g_x> g_y, so <psi|g_x> = <psi|P_Y g_x> = <psi|g_y><g_y|g_x>. Hence |<g_y|g_x>|^2 = p_x/p_y <= 1. Equality would make g_x a multiple of g_y; a neighbour z of x in Z in the support graph (there is one) would be non-orthogonal to y as well, a triangle.

(h2) x ~ y, so <g_x|P_Z|g_y> = 0 and <g_x|E g_y> = 2<g_x|g_y> - (3/2)<g_x|g_y> - (3/2)<g_x|psi><psi|g_y>. By the first formula <g_x|psi> = <g_x|g_y><g_y|psi>, so <g_x|E g_y> = <g_x|g_y>(1-3p_y)/2. As E psi = 0, g_x may be replaced by g_x - <psi|g_x> psi, whose squared norm is 1-p_x.
With |E g_y|^2 = (1-9p_y)/4 Cauchy-Schwarz gives (p_x/p_y)(1-3p_y)^2 <= (1-p_x)(1-9p_y). Now (1-3q)^2 + q(1-9q) = 1-5q, so p_x (1-5p_y) <= p_y (1-9p_y).

(h3) and the maximum of phi: for 0 <= q <= 1/9 (so 1-5q > 0)

    1/25 - phi(q) = (1-15q)^2/(25(1-5q)),     1 - 4 phi(q) - 9q = (1-9q)^2/(1-5q),     64 - 625 phi(q) - 495 q = (8-90q)^2/(1-5q),

and all three are >= 0. (phi(q) = (9/5)q + 4/25 - (4/25)/(1-5q) is concave; the two inequalities (h3) are its tangents at q = 1/9 and q = 4/45.)

(h4) The numbers 1-9p, summed over the ten events of X, give 10-9 = 1, and none is negative. An event with a single neighbour in some context contributes at least 1-9/25 = 16/25 > 1/2. QED

In the units of the code (t = 10 p): 10 - 4 t_x - 9 t_y >= 0, 128 - 125 t_x - 99 t_y >= 0, t_x <= 2/5.
The bound (h2) is the exact optimum of the local problem for x and y (numerical: leaf_sdp.py, 15 values of p_y, agreement to 5e-8), so its constant cannot be improved without further information.

## 9. Entries (i) and (j): pairs without a path, pairs far apart

**(i) Statement (3.92b).** Let x, z be two events of a context X in any realization (any sizes of the contexts), and let Y, Z be the two others in one of the two orders. If there is no path x - y' - z' - z with y' in Y, z' in Z, then p_x + p_z < 8/45.
This applies in particular if N_Y(x) is contained in N_Y(z), or N_Z(z) in N_Z(x).

*Proof.* Work with the f of these events; x and z also denote f_x and f_z. Consider the real parts of the inner products of psi, x, z, P_Y x, P_Z x, P_Y z, P_Z z. They are determined by p = p_x, q = p_z and the numbers a1 = |P_Y x|^2, a2 = |P_Z x|^2, b1 = |P_Y z|^2, b2 = |P_Z z|^2,
c = Re<P_Y x|P_Y z> + Re<P_Z x|P_Z z>, d = Re<P_Y x|P_Z z>, e = Re<P_Z x|P_Y z> as follows: <psi|v> = p for v = x, P_Y x, P_Z x and = q for v = z, P_Y z, P_Z z; <x|z> = 0; <x|P_Y x> = a1, <x|P_Y z> = <P_Y x|P_Y z> and so on (projections); <P_Y x|P_Z x> = <P_Y z|P_Z z> = 0 by (0.2).
Let U be the four vectors psi, x+z, P_Y x + P_Z z, P_Z x + P_Y z and W the three vectors x-z, P_Y x - P_Z z, P_Z x - P_Y z. Their real Gram matrices are

    Gram U =  1     p+q    p+q       p+q              Gram W =  p+q        a1+b2-c     a2+b1-c
              p+q   p+q    a1+b2+c   a2+b1+c                    a1+b2-c    a1+b2-2d    -c
              p+q   ...    a1+b2+2d  c                          a2+b1-c    -c          a2+b1-2e
              p+q   ...    c         a2+b1+2e

    A =   272    549  -1193   -892                    B =    433   -518  -1125
          549   1109  -2409  -1801                          -518    620   1346
        -1193  -2409   5234   3913                         -1125   1346   2926
         -892  -1801   3913   2926

A and B are positive definite: their leading principal minors are 272, 247, 51, 18 and 433, 136, 408. Multiplying entry by entry,

    tr(A Gram U) + tr(B Gram W) = 272 - 1530 (p+q) + 9228 d.                                                                                      (9.1)

(Coefficients: of p+q: 2(549-1193-892)+1109+433 = -1530; of a1+b2: -4818+5234-1036+620 = 0; of a2+b1: -3602+2926-2250+2926 = 0; of c: 2(-2409-1801+3913)-2(-518-1125+1346) = 0; of d: 2*5234-2*620 = 9228; of e: 2*2926-2*2926 = 0.)
The left side is positive, since Gram U is positive semidefinite and not 0. And d = Re<x|P_Y P_Z z> = 0, because it is a sum over the paths x - y' - z' - z. So p+q < 272/1530 = 8/45. If N_Y(x) is contained in N_Y(z), a path x - y' - z' - z would give the triangle z, y', z'. QED

Checks: matrices.py (integers) and path_cert.py; path_check.py verifies the authors' longer certificate (17 rational multipliers) as well. The exact optimum of this problem is 0.177660600 (numerical), so 8/45 = 0.1777... is nearly sharp.

**(j) Statement (3.93a).** Let x be an event of X in any realization and M a non-empty set of events of one context W (W = X is allowed if x is not in M), such that no event of M is adjacent to x or has a common neighbour with x. Then 9 p_x + p(M) <= 1. For a single event j also 9 p_j + p_x <= 1.

*Proof.* For j in M and each context V we have <g_x|P_V|g_j> = 0: if V contains x or j, this is <g_x|g_j> = 0; otherwise it is (0.3). So <g_x|E psi_M> = -(3/2)<g_x|psi><psi|psi_M> = -(3/2) conj(s_x) p(M). As E psi = 0, psi_M may be replaced by psi_M - p(M) psi, whose squared norm is p(M)(1-p(M)).
Cauchy-Schwarz with |E g_x|^2 = (1-9p_x)/4 gives 9 p_x p(M)^2 <= (1-9p_x) p(M)(1-p(M)), i.e. 9p_x + p(M) <= 1. The last claim is the first one with the roles exchanged. QED

In a maximal G events of different contexts are adjacent or have a common neighbour, so the statement is used for pairs of one context only (elem.py line 93 for the set of all far partners of i, projections.py line 112 for single pairs).
