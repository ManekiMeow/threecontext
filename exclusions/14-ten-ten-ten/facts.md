# Facts 1 to 7: the graph and probability facts that enter the model

Every fact of section 3 of ../14-ten-ten-ten.md except no. 8 (spectral bounds, section 5 of incidence.md), with a complete proof.
The proofs were derived for the review of the exclusion, independently of the older notes, with one exception: the first proof in section 9(i) is taken from the second audit (branch research/ghz31-32, commit 1a039a9, search/audit30/input/inputs.md, called
"inputs.md" below) and was checked. "The authors" are the authors of the notes and of the model. Section 13 compares the three sets of proofs.
The five scripts that belong to the proofs are in search/ten_ten_ten/facts/, all scripts in search/minimality_work/round10/elementary/review/facts/. They use integers or fractions unless "numerical" is said.

Status: complete. Sections 1 to 11 are the twelve entries (a) to (l); section 12 says where the facts enter the model, section 13 compares, section 14 lists the scripts.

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
The argument also works for one pair of contexts and a third one of any size:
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

**(i) Statement (3.92b).** Let x, z be two events of a context X in any realization (any sizes of the contexts), and let Y, Z be the two others in one of the two orders. If there is no path x - y' - z' - z with y' in Y, z' in Z, then p_x + p_z <= 1228250/6911641 < 8/45.
This applies in particular if N_Y(x) is contained in N_Y(z), or N_Z(z) in N_Z(x).

*Proof by two squares* (found by the author of inputs.md; I checked it by hand and by a formal computation). Let x and z also denote f_x and f_z, p = p_x, q = p_z, and take real parts of all inner products. Let P = P_Y, T = P_Z,
r = 2P-1, t = 2T-1 (reflections: self-adjoint isometries that fix psi) and

    u = (x, r x, t x),     v = (z, t z, r z)          (note the exchange of r and t in v).

* |u_k|^2 = <psi|u_k> = p and |v_k|^2 = <psi|v_k> = q for k = 1, 2, 3.
* u_1+u_2+u_3 = 2(P+T)x - x has the squared norm p (remark in section 1). So 3p + 2(<u_1|u_2>+<u_1|u_3>+<u_2|u_3>) = p, and the sum of the three inner products is -p; for v it is -q.
* <u_1|v_1> = <x|z> = 0, <u_2|v_3> = <r x|r z> = 0, <u_3|v_2> = <t x|t z> = 0. With g = <x|(P+T)z>: <u_1|v_2>+<u_2|v_1> = 2<x|Tz>+2<Px|z> = 2g and <u_1|v_3>+<u_3|v_1> = 2g.
  Finally <u_2|v_2> = <(2P-1)x|(2T-1)z> = 4D - 2g with D = Re<Px|Tz>. Only <u_3|v_3> is unknown.

Let b = (847, 1017, 765), a = (539, 369, 765), R = sum_k b_k (u_k+v_k), R' = sum_k a_k (u_k-v_k). Here b_k b_l + a_k a_l = 1060290 for each of the three pairs k < l, and |b|^2+|a|^2 = 3348830. In the cross terms the weights b_k b_l - a_k a_l
occur: 662508 for (1,2), 235620 for (1,3), 898128 for (2,2), 0 for (3,3). Therefore

    |R|^2 + |R'|^2 = (3348830 - 2*1060290)(p+q) + 2[662508*2g + 235620*2g + 898128(4D-2g)] = 1228250 (p+q) + 7185024 D.                       (9.1)

D = Re<x|P_Y P_Z z> is a sum over the paths x - y' - z' - z, so D = 0. And |R|^2 >= <psi|R>^2 = (847+1017+765)^2 (p+q)^2 = 2629^2 (p+q)^2. Hence 2629^2 (p+q) <= 1228250, and 45*1228250 = 55271250 < 55293128 = 8*2629^2.
If N_Y(x) is contained in N_Y(z), a path x - y' - z' - z would give the triangle z, y', z'; the other case is the same. QED

*Second proof* (mine, by positive definite matrices, independent of the first). Let U be the four vectors psi, x+z, Px+Tz, Tx+Pz and W the three vectors x-z, Px-Tz, Tx-Pz. The 4x4 matrix A (rows 272 549 -1193 -892 / 549 1109 -2409 -1801 / -1193 -2409 5234 3913 / -892 -1801 3913 2926)
has the leading minors 272, 247, 51, 18, the 3x3 matrix B (rows 433 -518 -1125 / -518 620 1346 / -1125 1346 2926) has 433, 136, 408, and tr(A Gram U) + tr(B Gram W) = 272 - 1530(p+q) + 9228 D. For D = 0 the left side is positive, so p+q < 272/1530 = 8/45.

Checks: matrices.py proves both identities coefficient by coefficient; path_check.py verifies the authors' certificate (17 rational multipliers) as well. The exact optimum of this local problem is 0.177660600 (numerical), so 8/45 = 0.17777... is nearly sharp.

**(j) Statement (3.93a).** Let x be an event of X in any realization and M a non-empty set of events of one context W (W = X is allowed if x is not in M), such that no event of M is adjacent to x or has a common neighbour with x. Then 9 p_x + p(M) <= 1. For a single event j also 9 p_j + p_x <= 1.

*Proof.* For j in M and each context V we have <g_x|P_V|g_j> = 0: if V contains x or j, this is <g_x|g_j> = 0; otherwise it is (0.3). So <g_x|E psi_M> = -(3/2)<g_x|psi><psi|psi_M> = -(3/2) s_x p(M). As E psi = 0, psi_M may be replaced by psi_M - p(M) psi, whose squared norm is p(M)(1-p(M)).
Cauchy-Schwarz with |E g_x|^2 = (1-9p_x)/4 gives 9 p_x p(M)^2 <= (1-9p_x) p(M)(1-p(M)), i.e. 9p_x + p(M) <= 1. The last claim is the first one with the roles exchanged. QED

In a maximal G events of different contexts are adjacent or have a common neighbour, so the statement is used for pairs of one context only (elem.py line 93 for the set of all far partners of i, projections.py line 112 for single pairs).

## 10. Entry (k): strict expansion

**Statement.** Let B and C be contexts of ten events each, all of positive probability, in a realization whose third context A has any size. Let M be a set of s events of one of B, C with 2 <= s <= 8. Then M has at least s+1 neighbours in the other one of B, C.

All neighbourhoods in this section are those of S; N_G(M) contains N_S(M), so the statement for S implies the one for G.

**Reduction.** Suppose that M in C has s events and at most s neighbours in B. Then at least 10-s events of B are not neighbours of M, and all their neighbours lie in the 10-s events of C outside M. So a failure for s in one direction is a failure for 10-s in the other direction.
B and C play the same role. Hence it is enough to show for s = 2, 3, 4, 5 that there are no sets D in C and U in B with |D| = |U| = s and N_B(D) contained in U (if M has fewer than s neighbours, add events to get U).

### 10.1 Rules

[v,w] = 9 Re<v|w>, |v|^2 = [v,v], t_i = [f_i,f_i] = 9 p_i. So [psi,psi] = 9, 0 < t_i <= 1 by section 1, and the t_i of a context have the sum 9 (the code uses 10 p_i instead). P = P_A. For i in B put T f_i = P_C f_i, for i in C put T f_i = P_B f_i, linear within each of the two contexts.

* (R1) [psi,f_i] = [psi,Pf_i] = [psi,Tf_i] = t_i.
* (R2) [f_i,f_j] = 0 for different i, j of one context and for non-adjacent i in B, j in C.
* (R3) [f_i,Pf_j] = [Pf_i,Pf_j] for all i, j. This is 0 if i in B and j in C are adjacent, by (0.2). Also [Pf_i,Tf_i] = 0 by (0.2).
* (R4) [f_i,Tf_j] = [Tf_i,Tf_j] for i, j in one context; [f_i,Tf_j] = [f_i,f_j] for i, j in different contexts, because f_i lies in the range of the projection.
* (R5) If all neighbours of i in the opposite context lie in a set U, then [f_i, sum_U f_j] = [f_i,psi] = t_i.
* (R6) V_i = 2(P+T)f_i - f_i satisfies |V_i|^2 = t_i (section 1, remark), [V_i,psi] = 3t_i, and for i, j in different contexts [V_i,f_j] = [f_i,f_j] + 2[Pf_i,Pf_j]. The second term is 0 if i and j are adjacent, the first one is 0 if they are not.

### 10.2 The basic inequality

Let D in C and U in B be sets, all neighbours of D in B contained in U, |U| = m. X = sum of f_j over D, Y = sum of f_i over U, d = |X|^2, u = |Y|^2, c = [PX,PY]. By (R5) [X,Y] = d, so |X-Y|^2 = u-d >= 0. For real a let kappa(m,a) be the smallest of the numbers (m-(1+a)k)^2/(mk), k = 1,...,m. Then

    (10.1)   kappa(m,a) d <= 9a^2 + (2a-1)d + (m-6a)u - 4c,
    (10.2)   4c >= (d+u)^2/9 - (u-d),
    (10.3)   0 <= 9a^2 + (2a-2-kappa(m,a))d + (m+1-6a)u - (d+u)^2/9.

*Proof.* Put Z_i = V_i - (X+a psi)/m for i in U. By (R4) sum_U [V_i,X] = 2[PY,X] + 2[TY,X] - [Y,X] = 2c + d. So m sum_U |Z_i|^2 = m u - 2(2c + d + 3a u) + (d + 2a d + 9a^2), which is the right side of (10.1).
For the left side let j in D have k_j neighbours; they lie in U. By (R6) and (R5) the sum of [Z_i,f_j] over the neighbours i of j is t_j - k_j(1+a)t_j/m. The f_j are orthogonal, so |Z_i|^2 >= sum over the neighbours j of i in D of [Z_i,f_j]^2/t_j. Summing over i and using
(sum of k_j numbers)^2 <= k_j (sum of the squares), m sum_U |Z_i|^2 >= sum_D m (t_j - k_j(1+a)t_j/m)^2/(k_j t_j) = sum_D t_j (m-(1+a)k_j)^2/(m k_j) >= kappa d.
(10.2): 4c = |P(X+Y)|^2 - |P(X-Y)|^2; the first term is at least [P(X+Y),psi]^2/9 = (d+u)^2/9, the second one at most |X-Y|^2 = u-d. (10.3) follows from both. QED

*Complements.* The events of B outside U have neighbours only in C outside D. So for |D| = m the inequalities also hold with (m; d, u, c) replaced by (10-m; 9-u, 9-d, 9-d-u+c): the two sums are psi-Y and psi-X, and [P(psi-X),P(psi-Y)] = 9-d-u+c.

### 10.3 Five events, four events

s = 5: take a = 1, m = 5. kappa = min of 9/5, 1/10, 1/15, 9/20, 1 is 1/15, and (10.3) reads (d+u)^2/9 <= 9 - d/15 < 9. So d+u < 9. The complement gives (9-u)+(9-d) < 9, i.e. d+u > 9. Contradiction.

s = 4: for every b we have -(d+u)^2/9 <= (b^2 - 2b(d+u))/9.
(10.3) with m = 4, a = 3/4, b = 27/4 and kappa = min of 81/64, 1/32, 25/192, 9/16 = 1/32 gives 0 <= 81/8 - (65/32)d - u.
The complement with m = 6, a = 4/3, b = 45/4 and kappa = min of 121/54, 4/27, 1/18, 25/54, 289/270, 16/9 = 1/18 gives 0 <= 481/16 - (17/9)(9-u) - (7/2)(9-d).
Twice the first plus the second is 0 <= 29/16 - (9/16)d - (1/9)u. But d, u >= 9-6 = 3, because the six other events have t <= 1. So the right side is at most 29/16 - 27/16 - 1/3 = -5/24. Contradiction.

### 10.4 Three events

Let |D| = |U| = 3. (10.1) for the complement with a = 5/3, m = 7 has kappa = min over k <= 7 of (21-8k)^2/(63k) = 1/21 (k = 3) and reads 0 <= 25 + (7/3 - 1/21)(9-u) - 3(9-d) - 4(9-d-u+c), i.e.

    (10.4)   0 <= -122/7 + 7d + (12/7)u - 4c.

**Case 1: some event r of C outside D has a neighbour in U.** The six other events of C outside D have t <= 1, so

    (10.5)   d + t_r - 3 >= 0.

For i in U let e_i = -1 if i is adjacent to r and e_i = +1 otherwise; K >= 1 is the number of neighbours of r in U. Put Q = (2P-1)Y and

    S1 = sum over i in U of |V_i - (6/31)psi - (3/10)X - (e_i/16) f_r|^2,        S2 = |psi - 2X - (10/33) f_r - (11/6) Q|^2.

The inner products are: sum_U [V_i,psi] = 3u; sum_U [V_i,X] = 2c+d; [psi,X] = d; [psi,f_r] = t_r; [X,f_r] = 0; |Q|^2 = u; [Q,psi] = u; [Q,X] = 2c-d; and h := [Q,f_r] = sum_U (2[Pf_i,Pf_r] - [f_i,f_r]) = sum_U e_i [V_i,f_r], by (R6), term by term.
Expanding, with sum_U e_i = 3-2K:

    (80/9) S1 = 8640/961 + (76/465) d - (400/279) u + (5/48 + (20/93)(3-2K)) t_r - (32/3) c - (10/9) h,
    S2        = 9 - (22/3) d - (11/36) u - (560/1089) t_r + (44/3) c + (10/9) h.

Now add (10.4), 4/21 times (10.5), (80/9) S1 and S2. All four are >= 0, h and c cancel, and the sum is

    -9/961 + (67/3255) d - (65/2604) u - c_K t_r,        c_1 = 0.0045..., c_2 = 0.43..., c_3 = 0.86...                                      (10.6)

Since d <= u and 67/3255 = 0.0205... < 65/2604 = 0.0249..., this is negative. Contradiction.
(Constants: -122/7 - 12/21 + 8640/961 + 9 = -9/961. d: 7 + 4/21 + 76/465 - 22/3 = 67/3255. u: 12/7 - 400/279 - 11/36 = -65/2604. c: -4 - 32/3 + 44/3 = 0. t_r for K = 1: 4/21 + 5/48 + 20/93 - 560/1089 = -17153/3781008.)

**Case 2: no event of C outside D has a neighbour in U.** Then (R5) holds in both directions, d = [X,Y] = u, so X = Y and TX = X. The sum of V_i over D is 2PX + 2TX - X = 2PX + X, its square is 8|PX|^2 + d, and it is at most 3 sum_D |V_i|^2 = 3d. So c = |PX|^2 <= d/4.
Also c >= [PX,psi]^2/9 = d^2/9, hence d <= 9/4. (10.4) gives 0 <= -122/7 + (61/7)d - (4/9)d^2. The right side increases for d <= 9/4 and is -1/14 at d = 9/4. Contradiction. QED

### 10.5 Two events

Let D = {x,y}, U = {b,e} contain all neighbours of x and y in B; the letters also denote the vectors f. Since |C| = 10 and |B| = 10, x and y have different neighbourhoods in B (section 5, last paragraph), and by (h4) not both have a single neighbour.
So, up to names, x has the single neighbour e and y has exactly the neighbours b, e. Then [x,e] = t_x, [y,b]+[y,e] = t_y, and c = [Px,Pb], because (x,e), (y,b), (y,e) are edges.

*An inequality from the eight other events of C.* W = sum of V_i over C minus D = 2psi + 2psi - psi - (2PX + 2TX - X) = 3psi - 2(P+T)X + X. [W,psi] = 27-3d and [W,Y] = 3u - 2c - 2d + d = 3u - d - 2c. With H = (11psi - 2Y)/4,

    0 <= 8 sum |V_i - H/8|^2 = 8(9-d) - 2[W,H] + |H|^2 = (120d + 8u - 32c - 135)/16.                                                        (10.7)

*The certificate.* Take the nine vectors psi, x, y, b, e, Pb, Pe, Tb, Te and the symmetric integer matrix M (lower triangle)

    psi    465
    x      243   3398
    y     -574   2694   3722
    b     1148   -207  -1750   3668
    e     1186    304  -2444   1961   4818
    Pb   -2150    496   3143  -7249  -3086  14498
    Pe   -2528   -510   5040  -4669  -9522   7755  19044
    Tb    -956  -2111  -1397  -3656    541   7752      0   7312
    Te   -1191  -4106   -703   -532  -5298      0  10025     -9  10596

Its leading principal minors are 465, 1521021, 415350958, 13317849774, 48703981982, 231805836711, 706150766212, 997674676656, 1647406022208, so M is positive definite. For the Gram matrix of the nine vectors

    sum of M_vw [v,w] = 4185 - 3720 d - 248 u + 992 c = 31 (135 - 120d - 8u + 32c).                                                              (10.8)

The left side is positive because psi is not 0. This contradicts (10.7). QED

*Coefficients of (10.8) by hand.* By 10.1 the inner products are linear in t_x, t_y, t_b, t_e, q = [y,b], c, |Pb|^2, |Pe|^2, |Tb|^2, |Te|^2, [Pb,Pe], [Tb,Te], [Pb,Te], [Pe,Tb], with [y,e] = t_y - q, [x,Te] = [x,e] = t_x, [y,Tb] = q, [y,Te] = t_y - q, [x,Pb] = c, and
[x,y] = [b,e] = [x,b] = [x,Tb] = [x,Pe] = [y,Pb] = [y,Pe] = [Pb,Tb] = [Pe,Te] = 0.
constant 9*465 = 4185; t_x: 3398 + 2(243+304-4106) = -3720; t_y: 3722 + 2(-574-2444-703) = -3720; t_b: 3668 + 2(1148-2150-956) = -248; t_e: 4818 + 2(1186-2528-1191) = -248; c: 2*496 = 992; q: 2(-1750+2444-1397+703) = 0;
|Pb|^2: 14498-2*7249 = 0; |Pe|^2: 19044-2*9522 = 0; |Tb|^2: 7312-2*3656 = 0; |Te|^2: 10596-2*5298 = 0; [Pb,Pe]: 2(-4669-3086+7755) = 0; [Tb,Te]: 2(-532+541-9) = 0; [Pb,Te] and [Pe,Tb]: the entries are 0.

*Remark.* This is the only place in section 10 where a matrix is needed, and the most delicate one: the largest possible value of 120d+8u-32c for this pattern is 134.672 (numerical), only 0.33 below the bound 135 (in the units of (10.7) the room is 0.02; with the sharper inequality 8[P(psi-X),T(psi-X)] <= 7|psi-X|^2 instead of (10.7) it is 0.04).

### 10.6 What was checked

matrices.py: minors (Bareiss, integers) and (10.8). three.py: (10.4), the expansion (10.6) in exact arithmetic for all 2401 patterns of edges between D, r and U, the numbers of case 2, and the identities behind S1, S2 for random weights on 320 choices in genuine realizations (H33 and its refinements; relative error 6e-16).
hall_mid.py: the numbers of 10.3 exactly, (10.1) to (10.3) on 2520 cases of genuine realizations without a violation.
The hypothesis of ten events is essential: in H33, with contexts of 9, 12, 12 events, three parallel lines have exactly three neighbours in the other context of twelve (case 2 with d = 9/4, where only (10.4) fails).

*The authors' proof for three events* (note 35) first uses two further degree patterns, then the six-cycle and two 22x22 integer matrices. I verified these too (note35.py: minors positive, identities exact; hall3.py: all numbers of the note). They are not needed any more. The proof in 10.4 also does not use the result for s = 2.

## 11. Entry (l): maximality of the completed graph

**Statement.** Let G be a maximal triangle-free graph as in section 4, all contexts of ten events, d_Y(x) = |N_Y(x)|.
(l1) Two events of different contexts are adjacent or have a common neighbour in the third context, and never both.
(l2) For x in X: N_Z(x) = {z in Z : N_Y(z) and N_Y(x) are disjoint}. So N_Y(x) determines N_Z(x) and conversely, and N_Y(i) is contained in N_Y(j) if and only if N_Z(j) is contained in N_Z(i).
(l3) If y is the single neighbour of x in Y, then N_Z(x) = Z minus N_Z(y), so d_Z(x) + d_Z(y) = 10.
(l4) For the degrees a = d_Y(x), b = d_Z(x): a, b >= 1, a+b <= 10 and (a,b) is not (1,1). This leaves 44 ordered classes. If x is the single neighbour of y in X, then y is not the single neighbour of x in Y.
(l5) If x and y are adjacent, N_Z(x) and N_Z(y) are disjoint, so d_Z(x) + d_Z(y) <= 10.

*Proof.* (l1) If x and y are not adjacent and have no common neighbour, the edge xy can be added without a triangle, contrary to the maximality. Adjacent events with a common neighbour form a triangle.
(l2) By (l1) for the pair x, z: z is adjacent to x if and only if x and z have no common neighbour in Y. The complement of N_Z(x) is the union of the N_Z(y), y in N_Y(x); it grows with N_Y(x). This gives one direction of the last claim, and exchanging Y and Z gives the other one.
(l3) is (l2) for N_Y(x) = {y}. (l5) is (l1).
(l4) a, b >= 1: section 0. a+b <= 10: section 6. If x and y are the single neighbours of each other, (h1) gives p_x < p_y and p_y < p_x (a single neighbour in G is the single neighbour in S, section 4). If (a,b) = (1,1), with neighbours y in Y and z in Z, then d_Z(y) = 10-1 = 9 by (l3),
hence d_X(y) <= 1 by the bound for y, so x and y are the single neighbours of each other. QED

## 12. How facts 1 to 7 enter the model

**The list of pair types** (Elem.possible in elem.py, ok in filt.py). "Strict" means: the inequality m <= u for m events with all their neighbours among u events is sharpened to m <= u-1 for 2 <= m <= 8 (section 10); for m = 1, 9 it is section 7. Every condition of the code is one of the following.

| pair | condition | proof |
|---|---|---|
| any event of class (a,b) | a <= 10-b and b <= 10-a, strict | the a neighbours in Y have all their Z-neighbours outside N_Z(x), and conversely |
| i, j in one context X | not both have a single neighbour somewhere | (h4) |
| " | N_Y(i) minus N_Y(j) is empty if and only if N_Z(j) minus N_Z(i) is empty; the same with i, j exchanged | (l2) |
| " | the union of N_Y(i) and N_Y(j) has b >= 3 events; the same in Z | strict, two events |
| " | for the number z of common neighbours in Z: z <= 10-b and b <= 10-z, strict; the same with Y, Z exchanged | no edge between the union in Y and the common neighbours in Z (triangle) |
| x in X, y in Y adjacent | not each other's single neighbour | (l4) |
| " | if y is the single neighbour of x in Y: d_Z(y) = 10 - d_Z(x) | (l3) |
| " | d_Z(x) + d_Z(y) <= 10 | (l5) |
| x in X, y in Y not adjacent | the number m of common neighbours in Z is >= 1; m <= 10-d_Y(x), d_Y(x) <= 10-m, m <= 10-d_X(y), d_X(y) <= 10-m, strict | (l1); no edge between N_Y(x) and the common neighbours |

After the strict form only the degree classes with a+b <= 9 and (1,9), (9,1) remain. An enumeration written from this table only (typelist.py) gives the same list as the stored model: 3,234 types, 1,646 without events with a single neighbour.
Leaving out sizes (typecount.py) gives 4,924 (no strictness), 3,637 (without 3, 7), 3,934 (without 4, 5, 6), 4,417 (without 3 to 7), 3,619 (without 2, 8); so sizes 2 to 8 are all needed for the list used. Random maximal triangle-free graphs show no type outside the list (graphs.py: 831 graphs with the properties of facts 2, 4 and 6 among 2,716; 5,563 of the 8,657 ordered types were met).

**Rows** (r = frequency of the pair type, t = 10 p summed over the type; line numbers of elem.py unless another file is named).

| line | row | fact | pairs or classes with a non-zero test value (usage.py) |
|---|---|---|---|
| 53 mass | 0 <= t <= (10/9) r | (a) | not counted separately |
| 75 | 16 r - 9 t_i - 9 t_j >= 0 if one of the two pairs of neighbourhoods is nested | (i): 10*8/45 = 16/9 | 108 of 244 |
| 81 | 15 D - 10 need r >= 0, for u = 1: 25 D - 160 r >= 0, D = sum of 10-9t over the common neighbours | section 6, last paragraph: 2/3 each, 32/5 for u = 1 | 179 of 812 |
| 84 | 10 r - 4 t_x - 9 t_y >= 0 and 128 r - 125 t_x - 99 t_y >= 0, y the single neighbour of x | (h3) | 40 of 72 |
| 87 | caps | (f), table | 2799 of 8625 |
| 93 | 10 - 9 t_i - (sum of t_j over all far j of the context) >= 0, summed over the nine partners | (j) for sets | 30 of 44 |
| projections.py 112 | 10 r - 9 t_i - t_j >= 0 for far pairs of a context | (j) for pairs | 186 of 576 |
| 99, 100 | sum over X of d_Y = sum over Y of d_X; symmetric roles of the two orders | counting of edges | equations |
| 102, 103 | at most one event with a single neighbour per context | (h4) | 40 of 56, 116 of 176 |
| 110 (case b) | 30 * frequency of events with a single neighbour >= 1 | definition of case (b) | 1 of 1 |
| d19.py 48 | refined caps for degrees (2,b), b <= 5 | (f), refined caps | capuse.py |

The last column is a numerical control on configurations on 408 graphs with the assumed properties: each row was compared with the average of the slack of the fact, computed directly (largest deviation 4.5e-15). The other rows belong to types that do not occur there; for them struct_rows.py checked that every row has exactly the coefficients of the fact and that the type satisfies its hypothesis. The caps also occur as multipliers in rows of other files; capuse.py compared the numbers in about 49,600 such rows with the table of section 6 and found no other number.
All rows are used in the non-strict form, which is weaker than what is proved.

## 13. Comparison

**With the authors' notes** (exclusions/01, 02, 04, 13 and notes 32, 33, 35). No error that affects a row was found. Differences:

1. The older list of conditions calls 30 "the smallest possible number of events". Only "no realization has fewer than 30 events" is proved, and only this is used (section 5).
2. Statement 3.17 is quoted for the caps, but its function uses only the lower bounds of the masses and gives weaker numbers (for example 10 p <= 10/9 for the degrees (2,2)). The caps need the two-sided bounds (a-1)/9 <= x <= a/9 of section 6. The numbers in the code are right; only the reference is incomplete.
3. The caps were first checked on a grid only, which is no proof. Section 6 is one; "elem.py caps" and captable.py now repeat it with fractions.
4. 3.82(b) in the notes excludes |N(M)| = |M|-1 by the statement that no event of a (10,10,10) realization has p = 1/9. For what the model uses (one and nine events) the absence of twins is enough (section 7).
5. 3.83(b) is written there as p_x/(1-p_x) <= p_y(1-9p_y)/(1-3p_y)^2. This is equivalent to p_x <= phi(p_y).
6. 3.92(b): the notes use 17 rational multipliers. Section 9 has two shorter proofs. The bound is strict; the model uses the non-strict form.
7. Theorem 1.6 (31 events in dimension 19): my proof merges the events with p < 1/9 instead of the last two steps of the notes.
8. Notes 32 and 33: same inequalities and the same 9x9 matrix. Note 35: replaced by the proof by two squares in 10.4 (no subcases, no 22x22 matrices).

**With the independent proofs in inputs.md** (another author). Statement by statement:

| fact | hypotheses | constants and strictness |
|---|---|---|
| p <= 1/9, sizes 9 and 12, at least 30 events | the same | the same |
| dimension (entry c), H33 of rank 20 | not treated there, except that H33 has rank 20 | - |
| paths, twins | there: three contexts of ten. Here also for a context X of ten and a context Y of at most eleven events, with any third context | the same |
| caps | the same: ten events in the opposite context | the 25 values agree, also 80/297 for (1,9) and 2/5. There by enumeration of faces, here by explicit weights. The refined caps (d19.py 48) and the counting consequence (line 81) are proved only here |
| 3.92(b) | the same | there p_i+p_j <= 1228250/6911641 = 0.177707 (sharper than 8/45), and p_i+p_j - 6D < 8/45 for all pairs, D as in (9.1). The second form is not used by the model. I took over the proof of the first form (section 9) after checking it; my own proof gives < 8/45 |
| 3.93(a) | the same (sets, also before completion) | the same |
| single neighbour | the same | the same bound phi, 1/25 and the two tangents; p_x < p_y strict in both |
| expansion, 4 to 6 events | the same: two contexts of ten | same inequality (their (1) is my (10.1)/(10.3)), same a, b, same penalties 1/15, 1/32, 1/18, same final -5/24 |
| expansion, 2 and 8 | there equal neighbourhoods are excluded with three contexts of ten, here the third context is arbitrary | same inequality, same matrix, same minors |
| expansion, 3 and 7 | there the absence of equal neighbourhoods and the result for two events are used, here neither | there note 35 with the two 22x22 matrices (determinants agree with note35.py), here 10.4 |
| maximality | the same | the same; a+b <= 10 is derived there from the expansion for any size, here from the masses |

There is no difference in a hypothesis, a constant or a strict sign that would change a row of the model. Both texts warn that contraction and expansion fail for larger contexts: H33 with one point split has sizes (10,12,12) and two events with equal neighbourhoods in the context of ten. This is consistent with the condition of at most eleven events in section 5.

## 14. Scripts

Exact, needed for the proofs: matrices.py (two squares and matrices of section 9, matrix of 10.5), three.py (10.4), captable.py (section 6), hall_mid.py (numbers of 10.3), dim.py (section 3: lemma, H33).
Exact, further control: caps.py, path_cert.py, path_check.py, hall2.py, hall3.py, note35.py, basic.py, typelist.py, typecount.py, capuse.py, struct_rows.py.
Numerical control on genuine realizations (H33, refinements, solutions of semidefinite problems with other context sizes): real.py, graphs.py, usage.py (log: usage.log), formal_test.py; exact optima of local problems (numerical): leaf_sdp.py, local_sdp.py. The directory explore holds searches only; nothing in this report rests on it.
Not rerun for the final version of this text, results taken from the logs: usage.py, graphs.py, formal_test.py, leaf_sdp.py, local_sdp.py. No proof depends on them.
