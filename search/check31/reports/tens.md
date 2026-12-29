# Area "tens": constants for contexts of ten events

All facts of the list hold. Files are relative to `search/unequal/` when they belong to the checked work, and to
`../programs/tens` when they are mine. "Any third size, real and complex" is meant for every statement; edges of the graph may carry overlap zero.

| id | statement | used in | verdict |
|---|---|---|---|
| T1a | nine events I of a context facing a ten: 3 sum_I sqrt(p_i) < 887/100; so 10p > 2431/9000 for every event of a ten facing a ten | joint_screen.py:41, 179; joint_limits.py:52-65; joint_five_marks.py:48; joint_path_energy.py:57, 96 | ok |
| T1b | two events of an eleven facing a ten: 10(p+p') > 2431/9000; n >= 2 of them: 18000 * 10p(group) >= 2431 n | joint_screen.py:181, 200; joint_limits.py:46 | ok |
| T2a | the rows with 2413/12000 | joint_strength.py:24, 28, 29, 34, 39 | ok (weaker than T1a) |
| T2b | two events of a ten with exactly one private neighbour each towards both other contexts: p_x+p_y < 37/200 | joint_strength.py:31 | ok, own certificate |
| T3a | each of two tens has an event with at most 4 neighbours in the other (if all these degrees are >= 5 there is no realization) | joint_counts.py:114 | ok, own short proof |
| T3b | two tens are not joined by a 3-regular graph | joint_counts.py:117, "large" | ok, own proof |
| T3c | two tens are not joined by a 4-regular graph, hence at least two of the 20 events have degree different from 4 | joint_counts.py:117, "different" | ok, own proof |
| T3d | two tens have at most 47 edges, if no event has more than 5 neighbours in the other ten | joint_counts.py:111 | ok in scope, own proof |
| T4 | two events of a ten have sum of caps >= 10/9; the caps of a context sum to >= 10 | joint_screen.py:52, 60-84, 128 | ok |

Trivial in scope: lower limits 30 (ten-ten) and 28 (ten-eleven) in joint_counts.py:109, since all degrees are at least 3. Out of scope
(only degrees <= 2): joint_counts.py:118-124. Row joint_strength.py:17 (36Q >= 649) is treated in the area "spectral".

## 1. Setting and tools

A, B, C: contexts, g_i, g_j, g_v their events, psi in the span of each, phases with <g_i,psi> = sqrt(p_i) > 0, q_j the probabilities in B.
E: a triangle-free graph containing all pairs of different contexts with nonzero overlap. H = 0/1 matrix of E between A and B, S = J-2H,
N(i) the neighbours of i in B, F_ij = <g_i, (2P_C-1) g_j>. The matrix F is a contraction.

(1.1) On an edge ij no v in C is a neighbour of both, so <g_i,P_C g_j> = sum_v <g_i,g_v><g_v,g_j> = 0 and F_ij = -<g_i,g_j>; off the edges
<g_i,g_j> = 0. As (2P_C-1)psi = psi:  sum_j sqrt(q_j) F_ij = sqrt(p_i),  sum_{N(i)} sqrt(q_j) F_ij = -sqrt(p_i),  hence
sum_j S_ij sqrt(q_j) F_ij = 3 sqrt(p_i); the same for the columns. The real part of F is a contraction with the same identities, so F may
be taken real. Nothing about C is used.

(1.2) Cap. With u = sum_{N(i)} q_j Cauchy gives 1 >= p_i/u + 4p_i/(1-u), i.e. p_i <= f(u) = u(1-u)/(1+3u) = 4/9 - u/3 - 4/(9(1+3u)).
f is strictly concave, f(1/3) = 1/9 is its maximum, f(1/2) = 1/10, f decreases for u >= 1/3.

(1.3) Capped simplex. For 0 <= p_i <= 1/9, sum p_i = 1:  sum p_i r_i <= (1/9) max_o sum_{i != o} r_i (ten events: the vertices have one
zero and nine entries 1/9).

(1.4) Dual. For real Y: 2 sum Y_ij sqrt(p_i q_j) F_ij <= sum p_i ((YY^T)^{1/2})_ii + sum q_j ((Y^TY)^{1/2})_jj, because
[[(YY^T)^{1/2}, Y],[Y^T,(Y^TY)^{1/2}]] >= 0 and [[1,-F],[-F^T,1]] >= 0. If Y_ij = u_i + w_j - (h_i+k_j)H_ij, then by (1.1)
sum Y_ij sqrt(p_i q_j) F_ij = sum p_i(u_i+h_i) + sum q_j(w_j+k_j).

(1.5) Nine events face at least twelve. If |A| = 9, all p_i = 1/9, equality in (1.2), so F_ij = S_ij sqrt(q_j) and all u_i = 1/3. The rows
have norm one, so they are orthonormal (contraction), and the common neighbours of any two rows have mass 1/12. Then sum q_j d_j = 3 and
sum q_j C(d_j,2) = 36/12 = 3, so sum q_j d_j^2 = 9 = (sum q_j d_j)^2 and every d_j = 3; 36 pairs of rows need 12 columns.

(1.6) Equal lists. If two events e, e' of one context have the same neighbours in another context Y, replace them by the unit vector along
sqrt(p)e+sqrt(p')e'. A triangle of the new event would use a neighbour y in Y of both and a neighbour of e or e', a triangle before. So the
merged system is a realization with one event less. For two events of a ten facing a ten or an eleven this contradicts (1.5).

`realization_test.py` (control only, not a proof) checks all identities of this section, the Gram rules of section 3 and the third
context identities of section 4 on 12 genuine realizations (H33 with random splittings, phases, a random complex unitary): defects <= 2e-15.

## 2. T1: nine events facing a ten

**Statement.** B a ten, I nine events of another context A (any size). Then h := 3 sum_I sqrt(p_i) < 887/100, and X := 1 - sum_I p_i > 2431/90000.

*From h to X.* If X <= 1/9, the concave function h on {0 <= p_i <= 1/9, sum_I p_i = 1-X} is minimal at a vertex: eight entries 1/9 and one
(1-9X)/9, so h >= 8 + sqrt(1-9X). Hence 1-9X < 0.87^2 = 7569/10000 and X > 2431/90000.
For A a ten X is the probability of one event. For A an eleven X = p+p' for the two events left out; the theorem is applied directly to the
nine others, no merger is needed. For a group of n >= 2 events of the eleven sum over its pairs: (n-1) t(group) > C(n,2) 2431/9000,
t = 10p, that is 9000 (11-9) t(group) - 2431 n > 0, the row joint_screen.py:200 (o[x]-9 = 1 for a ten gives the sum over single events).
The other rows are products of 9000t-2431 (or 9000(t+t')-2431) with t', with a cap slack n-mt' >= 0 or with a nonnegative weight.

*Reduction.* With (1.1) for the nine rows, h = sum S_ij sqrt(q_j) F_ij <= tr M^{1/2}, M = S Q S^T (9x9, diagonal 1, trace 9). Multiply columns by -1
so that each has an even number of -1; M does not change. Then the off-diagonal entries of B = S^TS are 1, -3, 5, -7, 9; put
k = (b^2-1)/8 = 0, 1, 3, 6, 10. K = sum of all k_ij, d_j = sum_i k_ij, c = K - max d_j. With q_j = (1-x_j)/9, x_j >= 0, sum x_j = 1:

    D := (81/16) tr (M-1)^2 = K - 1/2 - m + 5 sum x_j^2 + sum_{i<j} k_ij x_i x_j,   m = sum d_j x_j.                         (2.1)

1. rank M <= 8 gives h <= sqrt(72) < 8.87.
2. D >= 299/40 gives h < 8.869886. If a singular value t is >= b = 293/200, h <= t + sqrt(8(9-t^2)), decreasing for t >= 1 and < 8.87 at b.
   Otherwise sqrt(u) <= a + (u-a^2)/(2a) - (u-a^2)^2/(2a(a+b)^2), a = 37/40, summed over the nine eigenvalues with
   sum (u-a^2)^2 = 16D/81 + 9(1-a^2)^2.
3. K >= 8. tr (SS^T)^2 = tr B^2 gives sum_{i != k} (SS^T)_ik^2 = 16K. (SS^T)_ik = 10-2 dist(i,k), and the parities of the distances of
   three rows add up to an even number, so the nine rows split into two classes with even distances inside; there are at least
   C(4,2)+C(5,2) = 16 such pairs, each entry is 2 mod 4, so 16K >= 2*16*4.
4. c >= 7. Then d_j <= d := K-7, and 2K <= 10d, so K >= 9.
   * 10 <= K <= 15: sum_{i<j} k_ij x_i x_j = (1/2) sum k_ij (x_i+x_j)^2 - (1/2) sum d_j x_j^2, sum k_ij(x_i+x_j) = m, so Cauchy gives
     5 sum x^2 + sum k x x >= ((10-d)/2) m^2/(2Kd) + m^2/(2K) = (10+d) m^2/(4Kd). The bound K-1/2-m+(10+d)m^2/(4Kd) decreases on 0 <= m <= d;
     at m = d it is at least 299/40, with equality at K = 10.
   * K >= 16: by sum x_j = 1, D >= 9 - 1/2 - (1/20) sum (9-K+d_j)_+^2; a positive term needs d_j >= K-8, at most 2K/(K-8) <= 4 terms, each <= 4;
     D >= 7.7.
   * K = 9: all d_j <= 2, so all k_ij are 0 or 1: nine edges on ten vertices, one path (or point) and cycles. n^TBn = (sum n_j)^2 +
     4 sum (2-d_j) n_j^2 + 4 sum_edges (n_i-n_j)^2: null vectors vanish on the path and are constant on the cycles with sum zero, so rank 9 means exactly
     two cycles. The six pairs of lengths (3,3) ... (4,5) are certified directly (largest value 8.824775).
5. c <= 6: finite list, next paragraph.

*Enumeration (`t1_exact.py`, 46 s, log logs/t1_exact.log; floats only propose dual matrices).* Remove a column of maximal weighted degree. The Gram
matrix G of the nine others is a weighted graph (weights 1, 3, 6) on nine vertices of total weight c. The classes are complete: they are pairwise
non-isomorphic and sum 9!/|Aut| equals the coefficient of x^c in (1+x+x^3+x^6)^36. All 5^9 vectors h of products with the removed column are tried
(sorted within exchangeable vertices) with the necessary conditions: the removed column has maximal degree, K >= 8, det G is a square, h^T adj(G) h = 9 det G.
G singular (one class, c = 6): another nonsingular set of nine columns is used; G indefinite is discarded with an exact negative value.
Bound for every pair (G,h), b_j the columns of [G,h], R rational positive definite:  2h <= tr(G^{-1}R) + max_q sum q_j b_j^T R^{-1} b_j
(2 tr M^{1/2} <= tr L + tr L^{-1}M with L = V^{-T}RV^{-1}, G = V^TV; the maximum by (1.3)).

| c | classes | square determinant | pairs (G,h) | certified, largest value | open |
|---|---|---|---|---|---|
| 0, 1, 2 | 1, 1, 2 | 0 | 0 | | |
| 3 | 6 | 1 | 15 | 8.866877 | 0 |
| 4 | 13 | 5 | 323 | 8.866193 | 2 |
| 5 | 32 | 4 | 718 | 8.863229 | 0 |
| 6 | 87 | 22 (+1 singular) | 3821 | 8.852912 | 0 |

*The two open Gram matrices (`t1_open.py`).* Here tr M^{1/2} itself reaches 8.879 and 8.891, so the second row identity
sum_j (S_ij-3) sqrt(q_j) F_ij = 0 is needed. S = diag(theta) T diag(eps), F' = theta F eps; for 0 < L <= lam and any u_i

    2h <= tr L^{-1} + sum_i [a_i - 2u_i(a_i - theta_i b_i) + lam u_i^2 (10 - 6 theta_i c_i)],
    a_i = sum_j q_j T_ij (LT)_ij,  b_i = 3 sum_j q_j eps_j (LT)_ij,  c_i = sum_j q_j eps_j T_ij

(subtract u_i n_i, n_ij = (T_ij - 3 theta_i eps_j) sqrt(q_j), from the i-th row of T Q^{1/2}, which does not change the product with F'). For fixed
signs this is affine in q. All sign matrices with the given Gram matrix (24 and 30 up to the order of the rows), all 512 vectors eps, all ten
vertices and both theta_i in every row, exact integers: h <= 8.869521 and h <= 8.868298. Both < 8.87.

Verdict **ok**. Compared with TT_HIGH_STRICT.md: same route, own derivation and own lists (mine keep a few more pairs, 323 and 3821 instead of 320 and 3800,
as I use only the conditions named above); the bounds of the note agree.

## 3. T2: joint_strength.py, floors()

**T2a.** 2413/12000 = 0.2011 < 2431/9000 = 0.2701. All rows are 12000t-2413 times t', a cap slack, or summed over a cell of a ten. Implied by T1a.

**T2b.** *Statement.* x, y two events of a context (the size is not used), in each of the two other contexts exactly one neighbour of x that is
not one of y and exactly one of y that is not one of x. Then p_x+p_y < 37/200. The program applies it for a = 10, two events of the same context
(`not dest`) and `z[:2] == (1,1)` for both targets, where z = (only first, only second, both); 37r-20(t+w) >= 0 with t = 10p_x, w = 10p_y. Correct.
Cited proof: ONE_STEP.md ("Incomparable lists differing by one exchange"), certificate "four singletons" of one_step.py.

*Own proof (`t2_cert.py`, certificate t2_cert.json).* Groups: x; y; the rest of the context; in B and in C the private neighbour of x, that of y, the common
neighbours, the others. f_i = sum of the weighted events of group i, R_g = projection onto the span of group g. Real parts of the Gram matrix of the 61
vectors f_i, R_g f_i (g a group that may have contact with i). Rules, each derived from triangle-freeness:
R1 spans of two groups of one context, or without possible contact, are orthogonal (contact x-g only if g sees x; between B and C only if no
common neighbour among x, y). R2 <v,f_j> = <v,R_g f_j> for v in span g. R3 for a single event i: <R_g f_i, R_h f_i> = 0 for g != h, since neighbours of i in
different contexts are not adjacent; used only for x, y and the four private events. R4 f_g = sum_{i in context c} R_g f_i. R5 the masses of a context sum to 1.
This leaves 751 variables of modulus <= 1 and 609 equations. An integer certificate (denominator 10^8, positive definite 61x61 matrix by fraction-free
elimination, integer multipliers) shows that p_x+p_y >= 37/200 implies 0 <= -0.00199 + 0.00014. Optimum of the relaxation 0.18301. No cap,
no size and no maximality is used. (The four-dimensional reduction by the symmetries x<->y, B<->C gives only 0.193, so the projections are needed.)
Verdict **ok**.

## 4. T3: joint_counts.py, limits(10,10) = (30,47) and lines 114-117

A, B tens, d_i = |N(i)|, d'_j the column degrees, e the number of edges. The rows are multiplied by the probability of the root, which is >= 0.

**T3a.** Suppose all d_i >= 5. Then sum_j u'_j = sum_i p_i d_i >= 5 (u'_j = mass of the neighbours of j), so by concavity 1 = sum q_j <= sum f(u'_j) <= 10 f(1/2) = 1.
Equality: q_j = 1/10, u'_j = 1/2, all d_i = 5 (p_i > 0); then u_i = 1/2, p_i <= f(1/2), so p_i = 1/10, and equality in Cauchy gives F_ij = -1/5 on the edges, 2/5
elsewhere. All rows of F have norm one, so they are orthogonal; two rows with g common neighbours have product (9g-20)/25, which is never 0. Contradiction.
Any size of C. This also excludes 50 edges when all degrees are at most 5. NEAR_FIVE.md is not needed. Verdict **ok**.

**T3b, T3c.** *Step 1.* (1.4) with Y = S and M = SS^T/4, M' = S^TS/4 gives 3 <= sum p_i (M^{1/2})_ii + sum q_j (M'^{1/2})_jj, so by (1.3)

    Q := max_o sum_{i != o} (M^{1/2})_ii + max_o sum_{j != o} (M'^{1/2})_jj >= 27.

*Step 2, complete lists.* 1165 classes of 3-regular and 121790 classes of 4-regular 10x10 matrices under row and column permutations (generated with the
predecessor's program `reg_enum.cpp`: `reg4_all.txt`, made by run_all.sh, and `../rows/floors/reg3_twins.txt`). Completeness is proved independently: `t3_canon.cpp` computes own canonical forms (all classes
are different) and |Aut|; sum (10!)^2/|Aut| = 8302816499443200 and 1289144584143523800, equal to the numbers of labelled matrices counted row by row
(`t3_count.py`). Hence no class is missing.

*Step 3, `t3_reg_exact.cpp` (integers).* For Z = BB^T with an integer matrix B/2^28 and rho >= |Z^2-M|: (Z+sqrt(rho))^2 >= M, so M^{1/2} <= Z + sqrt(rho). The resulting
exact bound of Q is below 27 (largest 26.843464 and 26.999328) for all but 2 cubic and 6 quartic matrices (row masks, bit j = column j):

    3: 19 73 98 164 208 262 296 532 648 769 (Q = 27)      3: 41 50 84 131 152 262 352 584 644 769 (Q = 27)
    4: 27 116 204 294 408 449 533 553 674 834 (Q = 27.197) 4: 15 51 106 153 340 420 568 708 833 898 (Q = 27.162)
    4: 29 43 198 294 368 401 581 658 680 840 (Q = 27)      4: 147 204 226 282 308 325 519 553 600 928 (Q = 27)
    4: 15 170 212 281 338 420 562 588 609 897 (Q = 27)     4: 15 83 180 293 408 450 562 616 649 836 (Q = 27)

*Step 4, the third context.* x, y run over the 20 events of A and B, m_x their probabilities, a_x the weighted events. Gam = Re<a_x,a_y> has diagonal m, is zero inside
A, inside B and off the edges, and its edge entries have row and column sums m. Om = Re<P_C a_x, P_C a_y> = sum over v in C of real positive semidefinite matrices supported
on N(v), an independent set of the bipartite graph; Gam - Om >= 0; sum_{y in A} Om_xy = sum_{y in B} Om_xy = m_x. Let L = L^T >= 0 and vectors al, be, la satisfy
2L_xy = la_x+la_y on the edges and L_xy - (g_x(y)+g_y(x))/2 >= 0 on every independent set, g_x(y) = al_x for y in A, be_x for y in B. Then

    0 <= <L, Gam-Om> <= sum_x m_x (L_xx + la_x - al_x - be_x).

For each of the eight graphs there are rational L, al, be, la with all 20 brackets negative (`t3_two_cert.json`, `t3_six_cert.json`): largest brackets -0.0888, -0.0975 (cubic),
-0.1312, -0.1326, -0.1622, -0.1516, -0.1520, -0.1673 (quartic). `t3_cert_check.py` verifies them independently in fractions on all maximal independent sets (106 to 187
per graph). So no 3-regular and no 4-regular pair of tens exists, for any C, real or complex. No analysis of the equality case is needed.

*Use.* "large - root >= 0": in scope (all degrees >= 3) it says that not all 20 degrees are 3: T3b. "different - 2 root >= 0": one single event with degree
!= 4 is impossible because both sides have the same sum of degrees; none is T3c. The notes cited by the authors (95-cubic-analytic.md, 96-subcubic-independent.md; for
the quartic case the chain REGULAR_DEFECT, REGULAR_BUDGET, REGULAR_MOMENT, ONE_DEFECT, FINAL_DEFECTS, FOUR_REGULAR) are replaced by this proof; I did not check that chain.
For smaller degrees (<= 2) only the notes speak; out of scope. Verdict **ok**.

**T3d.** All mutual degrees <= 5 and e >= 48. e = 50 is T3a. For e = 48, 49 the degrees below 5 are: 4|4 (e = 49); 44|44, 44|3, 3|44, 3|3 (e = 48), rows|columns.
Rows of A, and columns, are pairwise different by (1.6).
*Inequality.* P = 1-J/10, Y = -2PHP in (1.4): Y_ij = d_i/5+d'_j/5-e/50-2H_ij, and with W = PHPH^TP, W' = PH^TPHP

    sum p_i r_i + sum q_j r'_j >= 0,   r_i = (W^{1/2})_ii - c_i,  c_i = 1 + d_i/5 - e/100.                                         (4.1)

By (1.3) it is enough that sum_{i != o} r_i < 0 for every o on each side; the list of types is closed under transposition, so rows suffice.
With codegrees m_ik, m_ii = d_i, D_i = sum_{j in N(i)} d'_j:  W_ik = m_ik - (D_i+D_k)/10 + sum d'_j^2/100 - (d_i-e/10)(d_k-e/10)/10, and W1 = 0.
*Large eigenvalue.* lambda_max(W) = t^2 > X = 71/10, unit eigenvector v, w = v_o^2 <= min(9/10, W_oo/X). The other eigenvectors span 8 dimensions orthogonal to 1 and v; for s > 0
sum_{i != o} (W^{1/2})_ii <= t(1-w) + s(71/10+w)/2 + (R-t^2(1-w))/(2s), R = tr W - W_oo. For s <= sqrt(X) this decreases in t, and at t^2 = X it is linear in w. Exact values minus
sum_{i != o} c_i, best s in {0.60,...,2.66}: at most -0.151, -0.071, -0.142, -0.136, -0.207 for the five types.
*Otherwise* sqrt(x) <= c0+c1x-c2x^2 on [0,X] (as in section 2 with a = 33/20, b = sqrt X), so sum_{i != o} r_i <= sum_{i != o} (9c0/10 + c1W_ii - c_i - c2 sum_k W_ik^2). The integers
m_ik have the row sums D_i-d_i and 0 <= m_ik <= min(d_i,d_k), at most d_i-1 if d_i = d_k. All symmetric integer matrices for which this bound is not negative for
some o are listed: none for four types, and for 44|44 (20 patterns of the missing incidences) 2398 matrices, 12 of them not positive semidefinite. For each of the
others W^{1/2} <= Y0 with a rational Y0 (Y0^2-W > 0) gives sum_{i != o} r_i <= -0.0886.
`t3_exact48.py`: all of this in integers and fractions, 41 s. A first program with another order, other bounds and floating-point spectra (`t3_edges.py`, `t3_dfs_input.py`, `t3_dfs.cpp`)
gives 201 matrices up to the exchange of equivalent rows and the maximum -0.0977.
Verdict **ok in scope**. The cited notes UPPER_48.md and UPPER_47.md claim 47 also when degrees >= 6 occur; their 27 certificates were not checked and are not needed.

## 5. T4: joint_screen.py

t = 10p, sum of t over a context = 10, t <= 10/9 by (1.2).
* Line 41: an upper bound of t that is <= 2431/9000 contradicts T1a.
* Line 52 (`o[0] == 10`, both marks in this ten): t_x+t_y = 10 - (eight others) >= 10-80/9 = 10/9.
* Line 128: `totals` adds for each context the upper bounds of the marks in it and of all groups of its other events; the groups of `groups` (by the marks they see, with the
  count of those seeing none) exhaust the context. So each total is >= 10.
* `mass_budget` (60-84), upper bound of the mass of `count` events of context x that see exactly the marks `bits`, by their lists in one target y (z the third context).
  (i) The lists are pairwise different: otherwise merge by (1.6); from a ten this contradicts (1.5), from the eleven it gives three tens, excluded by the audited theorem.
  (ii) An event of y that sees a mark in z which is also seen by the event of x is no neighbour (triangle): `pools` is 0 for these masks. (iii) A mark k in z not seen by the event has a
  common neighbour with it in y by maximality; if this is not the other mark (`edge` and the bit of the other mark), the list contains an unmarked event of y seeing k: the numbers
  C(.,k) of lists avoiding these masks are subtracted, with inclusion-exclusion for two marks. (iv) At most `num` events have degree h, and the caps 71/64 < 10/9 = 10/9 for h = 3, 4, 5
  do not decrease, so filling from the highest degree gives an upper bound; -1 (too many events) is a contradiction. (v) The minimum over both targets is allowed.
The caps themselves belong to the area "caps". Verdict **ok**.

## 6. Programs and what was not checked

Proof programs (all pass, logs/): t1_exact.py, t1_open.py; t2_cert.py; t3_canon.cpp, t3_count.py, t3_reg_exact.cpp, t3_two_cert.py and t3_six_cert.py (search), t3_cert_check.py; t3_exact48.py.
Second route for 48 edges: t3_edges.py, t3_dfs_input.py, t3_dfs.cpp. Exploratory programs are not kept.
Trusted: exact integer arithmetic of Python and of g++ (__int128 with the size checks in the source), isomorphism test of networkx in t1_exact.py (the mass formula tests it).
Not checked, and not used in scope: 47 edges with degrees >= 6, the bounds for degrees <= 2, the author's chain for the quartic case.
