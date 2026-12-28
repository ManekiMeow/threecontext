# Part "checker": the exact check of the two certificates

## 0. Result

* The procedure of checkE.py / verify.py is sound (section 1). It assumes that EVERY row that is not refused is valid, not only the rows with a multiplier.
* A second program (myverify.py, own code, no import from the authors) confirms both contradictions with integers and fractions only (section 2). It uses only the
  rows with a multiplier. The leftover is bounded by a priori bounds that follow from the definition of the variables; no interval arithmetic and no zero
  propagation on rows is needed.

      case      constant c                       leftover, exact upper bound        c + leftover <=                    leftover/|c|
      noleaf    -9223109343727058174710262033    493172992742349654872742370        -8729936350984708519837519663      0.0535
      leaf      -8588222078753947367015002585    4385167862547116999344621563       -4203054216206830367670381022      0.5106

* No wrong certificate passed: 52 + 47 mutations of the two certificates, and 6,000 random models with a known solution (section 3).
* One gap in the organisation of the review, not in the proof: five lines that carry no multiplier are used by checkE.py but were not assigned to a referee. One of
  them, rootwords.py:root:161, is indispensable for the official check of the case "leaf" (section 1.8). It is valid, and section 2 does not need it.

Terms. Three contexts A, B, C of ten events; g_i unit vectors, f_i = g_i<g_i|psi>, p_i = |f_i|^2; graph = maximal triangle-free completion of
the graph of the nonzero inner products between different contexts, so events that are not adjacent are orthogonal; N_X(i) = neighbours of i in the context X. "Leaf" = event with exactly one neighbour in one of the two other contexts. x = vector of the n = 152,959 averages defined in
control/evalmodel.py, x_0 = 1. A row is an integer linear form in x: equation E(x) = 0, inequality I(x) >= 0, or symmetric matrix G(x) of forms, positive semidefinite.

## 1. Soundness of checkE.py and verify.py

Assumption (V). For the x of every realization all rows hold whose line is not in UNCHECKED; the last inequality (elem.py:problem:110) only if there is a leaf.
Let the program end without an exception and print c*ONE + e < 0, ONE = 2^44. Claim: there is no realization of the case. Suppose there is one, with vector x.

### 1.1 Frequencies

The variable (t,'r') of a pair type t is the probability that a random pair has the type t: uniform order of the three contexts, i uniform in the first context,
j uniform among the nine other events of the first context (type of two events of one context) or among the ten events of the second one. Hence 0 <= r_t <= 1.
The function frequencies() returns exactly these 4,924 variables and asserts the coefficient 1. Types that differ by exchanging i and j, or the two contexts
that are not fixed, have equal frequencies, because the average runs over all orders; they share one variable.
verify.keep returns the types that satisfy the graph facts, in the case "noleaf" only those without a leaf. A type that contradicts a fact occurs in no realization, so
its frequency is an average over the empty set: 0. The list is complete: my own enumeration from facts 2, 4, 6, 7 (mytypes.py) gives the same 3,234 and 1,646 variables,
and every type that satisfies the facts has a variable in the model.
The variables ('four','edge_comm',d,e,a,b) are averages over the adjacent pairs with the degrees d and e. The type of an adjacent pair is determined by its degrees (no
common neighbour), so these variables are 0 if this type does not occur.

### 1.2 vanish(): zeros propagate

Let Z be a set of variables that vanish at x, and let the "live" terms of a form be those outside Z. nn is the set of the variables known to be nonnegative: x_0
and every variable with a row c x_j >= 0, c > 0 (inequality or diagonal entry of a Gram block). Each step of the program is one of these:
 (a) an equation with one live term c x_j = 0: x_j = 0;
 (b) an equation whose live terms have coefficients of one sign and variables in nn: a vanishing sum of terms of one sign, so all terms vanish;
 (c) an inequality or a diagonal entry (>= 0) whose live terms have negative coefficients and variables in nn: a sum of terms <= 0 is >= 0, so all vanish;
 (d) an off-diagonal entry G_ab such that G_aa or G_bb has no live term: |G_ab|^2 <= G_aa G_bb = 0, so (a) and (b) apply to the form G_ab = 0.
In the code: kind k = 0, 1, 2 for equation, inequality or diagonal, off-diagonal; "same" is (b)/(c) (for k = 1 only negative coefficients), "k!=1 and len(g)==1" is (a).
Off-diagonal entries are skipped unless one of the two diagonal entries is dead. If the constant x_0 = 1 would have to vanish, the program stops with an exception. By
induction every variable in the returned set vanishes at x.

### 1.3 exclude(): the counting part

Integers y_i (any sign) for equations and q_i >= 0 for inequalities give R(x) = sum y_i E_i(x) + sum q_i I_i(x) >= 0. The program requires that every live term of R has a
negative coefficient and a variable in nn, and that x_0 does not occur. So R(x) <= 0, all these variables vanish, and they are removed from the list of types before
vanish() is run again. (In the certificate: equations 24602, 24607, 24619, 26026 with 10, 10, -81, 90, inequalities 113881, 113913 with 81, 810. R has 25 terms,
22 of them live; section 2.2 proves the same exclusions by hand.)

### 1.4 interval(): bounds with outward rounding

Claim: at every moment lo_j <= ONE x_j <= hi_j for all stored integers. It holds at the start: lo_0 = hi_0 = ONE, and 0 <= x_j <= 1 for the live frequencies.
Let sum_j c_j x_j >= -w/ONE be valid with an integer w >= 0 (w = 0 for inequalities, diagonal entries and both directions of an equation). Put U_k = c_k hi_k for c_k > 0 and
U_k = c_k lo_k for c_k < 0, so ONE c_k x_k <= U_k. If all U_k with k != j are known, then ONE c_j x_j >= -rest with the integer rest = w + sum_{k != j} U_k. Hence
   c_j > 0:  ONE x_j >= -rest/c_j      > -floor(rest/c_j) - 1    (this is v = -(rest//c)-1),
   c_j < 0:  ONE x_j <=  rest/(-c_j)   <  floor(rest/(-c_j)) + 1  (this is v = rest//(-c)+1).
With one unknown U_k only this variable is treated, with two or more none (n > 1 returns). Within one call the bounds in t are not changed by the updates: for c_j > 0 the sum
uses hi_j and changes lo_j, and conversely; every variable occurs once in a form.
Off-diagonal entries: with integers a, b such that ONE G_aa <= a, ONE G_bb <= b one has ONE |G_ab| <= sqrt(max(a,0) max(b,0)) <= isqrt(max(a,0) max(b,0)) + 1 = w, and both
signs are used. The sum of the live terms may be used in place of the form, since dead variables are 0. The number of rounds and the stopping rule only affect the quality.

### 1.5 The final sum

Let y_i be integers, q_i >= 0 integers, L_b lower triangular integer matrices. Then
   S(x) = sum y_i E_i(x) + sum q_i I_i(x) + sum_b tr(L_b^T G_b(x) L_b) >= 0,
because tr(L^T G L) = sum_k (L e_k)^T G (L e_k) >= 0. The matrix L L^T is never computed approximately: it is the exact integer matrix with the entries
(L L^T)_ac = sum_{k<=c} L_ak L_ck for c <= a; the program's zip(row_a,row_c) stops at the shorter row c, which has c+1 entries. For symmetric G
   tr(L^T G L) = sum_a (L L^T)_aa G_aa + 2 sum_{a>c} (L L^T)_ac G_ac ;
the program uses the factor 1 on and 2 below the diagonal and asserts G_ac = G_ca as forms, the shape (row a has a+1 entries, as many rows as the block) and type int.
Collecting coefficients, S(x) = c + sum_{j != 0} v_j x_j with integers c, v_j. Dead variables contribute 0, and for the others ONE v_j x_j <= max(v_j lo_j, v_j hi_j).
A live variable with v_j != 0 but without bounds raises a KeyError, it is not skipped. So 0 <= ONE S(x) <= ONE c + e, which contradicts ONE c + e < 0. QED
All numbers are Python integers. For the multipliers and factors the program asserts this, for the coefficients of the rows it does not. I tested it: partial models, built by the official code for three
sets of degree classes, contain all 151 code lines that make rows, and all of their 1.7 million coefficients have the type int; the code that makes rows contains no division, float or fraction.

### 1.6 Refused rows

UNCHECKED covers 45 inequalities and 2 Gram blocks of the model: coupled.py:apply:158 (row 135514), coupled.py:D:159 (135515, 11 - 8D >= 0), coupled.py:apply:163 (135517),
fastcancel.py:apply:58 (42 rows from 140303 on), pencil.py:pencil:19 and :21 (blocks 11758, 11759). I checked their content by the names of the variables. The row 81 - 4Q >= 0
(135516, "coupled.py:Q:159") is used.
Can an index refer to a refused row? No. Row and tag are read with the same index, and the tag is tested for every row of the main part, of the factors and of the counting part. A negative
index -k is Python's k-th row from the end, for rows and tags alike, so it is tested correctly too. Rows and tags cannot get out of step: class T overrides append,
extend, insert, pop, del, += and item assignment; assignments of a new list keep the tags by object identity; no module calls remove, sort or reverse on these lists; the
stored model has no row with an unknown tag. line() skips only the helper "mass", so its rows carry the line of the caller; other helpers (twice.arrow, pencil.pencil) carry their own line.
Can a refused row have an influence? No. vanish(), interval() and the set nn see only the list of conditions(), which leaves refused rows and whole refused blocks out; exclude() and the
final sum test the tag. The other inputs of vanish() are the two definitions in 1.1.

### 1.7 The two cases

"Some event of the completed graph is a leaf" and "none is" exhaust all graphs. Without leaves the types with a leaf have frequency 0. Every other row is valid for all
realizations, so also for those without leaves; the model is built on the same list of degree classes and is the same list of rows. The only row that needs a leaf is the last
one: problem() uses the argument "case" only in its last step, where it appends 30 sum r_t - 1 >= 0, summed over all types (all orientations) of two events of one context whose first event is a leaf. That
sum is the probability that a uniformly random event is a leaf, at least 1/30 if there is a leaf. It is row 147774; I compared it with this formula term by term. In the
case "noleaf" the list ends before it, and the certificate does not use it (index 147774 raises an exception).

### 1.8 Rows without a multiplier

vanish() and interval() use all 195,546 rows that are not refused (195,545 without leaves). Five lines have no multiplier in either certificate, are not refused and are missing in the list of used
lines that was divided among the referees (used_lines.json, parts.txt):
   coupled.py:apply:132 (20 rows, all identically 0 = 0), edge_commutator.py:build:82 (44), :85 (1), :140 (1), rootwords.py:root:161 (8).
Official check on the stored rows with these lines refused in addition:
   noleaf, all five refused:            same result, (c ONE + e)/|c ONE| = -0.235393;
   leaf, all but root:161 refused:      same result, -0.702499;
   leaf, all five refused:              NO conclusion, (c ONE + e)/|c ONE| = +262,487.
So root:161 is indispensable for the official check of the case "leaf". It says 8 x_j = 0 for the variables x_j = ('four','word',(1,b),'bacb'), b = 2, ..., 9; they and the equal
variables comm_uz(1,b) have coefficients of about 36,000 |c| in the weighted sum.
Proof of the row. x_j is the average of Re<g_i|P_B P_A P_C P_B|g_i> over the events i with a single neighbour y in B. There P_B g_i is a multiple of g_y, and <g_y|P_A P_C|g_y> =
sum over a in A, z in C of <g_y|g_a><g_a|g_z><g_z|g_y> = 0, because a nonzero term would be a triangle. QED
Lines 82, 85, 140 and 161 are proved in the report of the part "words", which calls them "not used"; for 161 and the official check this is wrong. The program of section 2
uses none of the five lines, so the list of used lines is complete for it.

## 2. Independent verification (myverify.py)

### 2.1 Input

The stored rows of the model (27,630 equations, 147,775 inequalities, 20,188 Gram blocks), the names of the variables, and the certificate. Every used row must belong to a line that
is not refused and that is assigned to a referee. Rows used: noleaf 9,678 equations, 48,859 inequalities, 7,307 blocks from 137 lines; leaf 16,630, 91,571, 13,068 from
140 lines. The set of lines equals used_lines.json. The weighted sum is formed with my own integer arithmetic (matrix products split into 18-bit parts); two evaluations of
both sides at random integer points modulo 2^61-1 and 2^31-1 agree.
The stored rows are the official model: the official functions, applied to them, reproduce the logs of verify.py exactly in both cases (c ONE and e, 42 digits, and 57,932 and 100,512
vanishing variables); e depends on all rows through interval().

### 2.2 Which pair types occur

Write e(m) for the least number of neighbours of m events of one context in another context: e(m) = m+1 for 2 <= m <= 8, e(m) = m for m = 1, 9, 10 (fact 6).
Maximality (fact 7): events of different contexts are adjacent if and only if they have no common neighbour in the third context. Fact 4: at most one leaf in each context, and p_x < p_y for a leaf x with
the single neighbour y. Fact 2: no two events of a context have the same neighbours.

Lemma 1. In a realization every pair (i,j) satisfies the following conditions.
 (0) If no event of S (in one context) is adjacent to an event of U (in another one), then e(|S|) <= 10 - |U|. This holds for S = N_B(i), U = N_C(i).
 (1) i in A, j in B are not each other's only neighbours. If N_B(i) = {j}, then N_C(j) is the complement of N_C(i) in C.
 (2) No event has one neighbour in one context and at most two in the other one.                                                             [rule R1]
 (3) For i, j in A: not both are leaves; i has a neighbour in B that j does not have if and only if j has a neighbour in C that i does not have, and the same with i, j exchanged;
     not both statements are empty; |N_X(i) u N_X(j)| >= 3 for X = B, C; with M_X = N_X(i) n N_X(j), U_X = N_X(i) u N_X(j): e(|M_B|) <= 10 - |U_C| (if M_B is not empty) and
     e(|U_B|) <= 10 - |M_C|, and the same with B, C exchanged.
 (4) For adjacent i in A, j in B: no common neighbour; not both have nine neighbours in the other's context and one in C.                    [rule R2]
 (5) For non-adjacent i in A, j in B: at least one common neighbour. If both have a single neighbour in C, then |N_A(j)|, |N_B(i)| <= 8.      [rule R3]
     If |N_B(i)| = 1 and |N_C(i)| = 9, then j is not a leaf, and the same with i, j exchanged.                                              [rule R4]
 (6) Without leaves moreover e(1) = 2 and e(9) = 10, and all degrees are at least 2.
Proof. (0) N(S) lies outside U. A neighbour of i in B and one in C are not adjacent (no triangle).
(1) If each is the only neighbour of the other, p_i = <f_i|psi> = sum over B of <f_i|f_y> = <f_i|f_j>, and also p_j = <f_j|f_i>. So p_i = p_j, while fact 4 gives p_i < p_j. If N_B(i) = {j}, an event z of C
that is not adjacent to i has a common neighbour with i in B, which is j; an event z adjacent to i is not adjacent to j.
(2) Let N_B(x) = {y}, |N_C(x)| <= 2, S = N_A(y). By (1) N_C(y) is the complement of N_C(x), so N_C(S) lies in N_C(x) and has at most two events. By (1) |S| >= 2, so |N_C(S)| >= 3. Contradiction.
(3) Let y be adjacent to i and not to j. Then y and j have a common neighbour z in C; z is not adjacent to i, else i, y, z is a triangle. The converse is the same argument. If both
statements are empty, i and j have the same neighbours. The rest is fact 6 and (0): an event of M_B is adjacent to i and j, so not adjacent to any event of U_C; an event of U_B is
adjacent to i or j, so not adjacent to any event of M_C.
(4) Suppose |N_B(i)| = |N_A(j)| = 9, N_C(i) = {z}, N_C(j) = {z'}. Then z != z' (no triangle), z has a neighbour in B only outside N_B(i), so exactly one, and z' has exactly one neighbour in A.
Two leaves in C, against fact 4.
(5) Let N_C(i) = N_C(j) = {z} and |N_A(j)| = 9. Then N_A(j) = A \ {i}, and z is adjacent to no event of N_A(j), so N_A(z) = {i}, N_C(i) = {z}, against (1). If N_B(i) = {y} and |N_C(i)| = 9,
then |N_C(y)| = 1 by (1), so y is a leaf of B; j is not adjacent to i, so j != y, and j is not a leaf by fact 4.
(6) An event z of the other context outside N(S), |S| = 9, has all its neighbours in the one remaining event, so z would be a leaf.  QED

A type is (colours, adjacency, counts), counts[X] = numbers of further events of X adjacent to i only, to j only, to both. Lemma 1 is a condition on these numbers. The program enumerates
all types and finds: 3,031 types up to symmetry (8,175 with orientation) that can occur, and 1,580 (4,263) without leaves. All of them have a variable.
Without the rules R1 to R4 and (6) one gets the authors' lists of 3,234 and 1,646. The rules replace the propagation of zeros on the rows: the types that survive vanish() and the counting part
are exactly these 3,031 and 1,580. (R1 excludes 174 types, R2 one, R3 seven, R4 twenty-one, (6) sixty-six. In the rows the 66 come from 12 rows of marginals.py:capacity:82, the 203 from 12 rows of
projections.py:through_cell:267, :grouped:171 and marginals.py:capacity:82 and from the counting part.)
Control: 586 stored graphs and 9 random graphs with a leaf that satisfy all facts contain 2,935 and 3,156 oriented types, all in the list.

### 2.3 A priori bounds

Every variable x_j is an average over an event S_j (a set of oriented pair types, or roots i of a degree class); P(S_j) = its probability. If no type of S_j can occur, x_j = 0.
Otherwise lo_j P(S_j) <= x_j <= hi_j P(S_j) with lo_j <= 0 <= hi_j from the following table. Only p_i <= 1/9, |<u|v>| <= |u||v| and |P u| <= |u| are used, and |S_N|^2 = p(N) <= min(1,|N|/9) for
the sum S_N of the f_y over a set N of events of one context. Definitions as in control/evalmodel.py: i is a root in A, P_X the projection to the context X, t_i = 10 p_i <= 10/9, Z_ij = |<g_i|g_j>|^2 <= 1.

   pair entries (type, ...)      10 Re<u|v>, u, v among psi, f_i, f_j, sums S over cells, projections P_T f_i, P_T f_j to cells T: |x| <= 10|u||v|, |f|^2 <= 1/9, |P_T f| <= 1/3; squares >= 0.
                                 If S is the sum over the complete neighbourhood of the root in a context, <S|f_i> = <psi|f_i> = p_i, so the entry lies in [0, 10/9].
   energy: t_i Z_ij              [0, 10/9]              d19 square: Z_ij                      [0, 1]
   half_product, product: t_i t_j/2;  edge2, half_second: t_i^2/2;  marked_energy: t_i t_j Z_ij/2                              [0, 50/81]
   edge4: Z_ij^2;  norm: |<g_j|P_X|g_i>|^2;  C: |P_C P_B g_i|^2;  diag, diag_mix, intra, inter: products of two sums of Z_iy over neighbours y of i in one context,
                                 each sum is at most |P_X g_i|^2 <= 1                                                          [0, 1]
   X, comm_uz, comm_uw, word: Re<u|v> with |u|, |v| <= 1;  mix: Re(<g_j|P_B|g_i>* <g_j|P_C|g_i>)                               [-1, 1]
   path_norm: |eps|^2, path_mix: Re(<g_j|P_X|g_i>* eps), eps = 4<g_j|P_B P_C + P_C P_B|g_i> - 9 sqrt(p_i p_j), |eps| <= 4*2 + 9/9 = 9      [0, 81], [-9, 9]
   edge_comm: Re(c_a* c_b)/10, c_0 = 10<g_j|g_i>, c_1 = sqrt(t_i t_j) <= 10/9, c_2, c_3, c_4 = 10<g_j|w>, |w| <= 1             +- w_a w_b/10, w_1 = 10/9, the others 10
   nonedge_comm: sum over the non-neighbours j in B of Re(<g_j|u>* <g_j|v>), |u|, |v| <= 1 (Bessel, Cauchy-Schwarz)            [-1, 1]
   mass2, mass_mix: product of two sums of t_y over neighbours, divided by 64 (each sum <= 10)     [0, 100/64];      qm: such a sum times a sum of Z, divided by 8     [0, 10/8]
   swap: |<g_j|S_N>|^2 or the real part of a product of two such numbers      [0, 1], [-1, 1]
   incA: Re<P_A u|P_A v>, twice: 10 Re<u|v>, u, v among f_i, S_B, S_C (sums over the neighbours in B, C), P_B f, P_C f and P_C S_B, P_B S_C, P_C P_B f, P_B P_C f: norms as above
   pathcov, with m common neighbours y: 0.1 sum_y of 100|<f_i|f_y>|^2 + 100|<f_j|f_y>|^2 + 2 X_iy X_jy, of (X_iy + X_jy) t_y, of t_y^2, where X = 10 Re<f|f>, |X| <= 10/9:
                                 [0, 40m/81] (the summand is >= (X_iy + X_jy)^2), [-20m/81, 20m/81], [0, 10m/81]
   sum, fifth (no event):        let Q, K be the sums of tr P_X P_Y and tr P_X P_Y P_X P_Y over the six ordered pairs X != Y, R the sum of tr P_A P_B P_C P_B over the six orders, W the sum of the sixty
                                 numbers Re<P_C P_B g_i|P_B P_C g_i>. The variables are Q/32, R/32, (K - Q/2 + 3/8)/32 and W/64. Every trace tr P_X P_Y is <= 10, so 0 <= Q, R <= 60 and |W| <= 60; from
                                 0 <= M = P_Y P_X P_Y <= 1 follows 0 <= tr M^2 <= tr M, so 0 <= K <= Q and |K - Q/2| <= 30:   [0, 60/32], [0, 60/32], [-30/32, 61/32], [-60/64, 60/64]
   moments (no event): averages over tuples of distinct events with given edges, in which every single event, and every pair of events of different contexts, is uniformly distributed.
                                 Without mark [0, 1]. Mark t_i: [0, 1], since the average of 10 p over a context is 1. Marks i, j, that is 10 Re<f_i|f_j>: [-1, 1], since |<f_i|f_j>| <= sqrt(p_i p_j)
                                 and the average of sqrt(p) over a context is <= 1/sqrt(10). Adjacent pair with both marks: exactly 10 <psi|psi>/100 = 1/10.
   zero, because there is no triangle: for a root with a single neighbour y in B the vectors P_B g, P_B f and S_B are multiples of f_y, and <f_y|P_A P_C|f_y> = 0 (1.8). So
                                 word((1,b),bacb) = comm_uz(1,b) = 0 and incA((1,b),a,c) = 0 for a in {1,3}, c in {5,7} (u = S_B or P_B f, v = P_C S_B or P_C P_B f).

Controls. (i) Ten configurations with positive Gram matrices (three orthonormal sets whose spans contain psi, p_i <= 1/9 attained, dimensions 10 to 28, real and complex; the graph is chosen independently
of the vectors, so the three statements that use zeros of the graph are left out): no bound is violated, 18 of the 42 kinds of bounds are attained. (ii) 24 formal configurations with the right zeros (14 with a leaf; F is not
positive, so they say nothing about the size of the bounds): no variable is nonzero when its event does not occur. (iii) The three statements that use zeros of the graph (complete neighbourhood, 1/10, no triangle) hold
to rounding on 12 formal configurations.

### 2.4 The leftover

Lemma 2. Let S(x) = c + sum_j v_j x_j and m_j = max(v_j lo_j, v_j hi_j) >= 0. For an oriented type t let C_t be the sum of m_j over the variables j whose event contains t, averaged over the orientations of t. Then
sum_j v_j x_j <= sum over the variables without event of m_j + max C_t over the types with both events in one context + max C_t over the types with events in two contexts.
Proof. v_j x_j <= m_j P(S_j) = m_j sum_{t in S_j} r_t. The frequencies of all oriented types with both events in one context are >= 0 with sum 1, and so are those with events in two contexts, and
frequencies in one orbit are equal.  QED     (For the frequency itself v_t r_t is used, also if negative.)

Results, exact (Fraction), printed as decimals:
   noleaf: terms without event 0.046501 |c|, same context 0.006726 |c|, two contexts 0.000244 |c|, together 0.053471 |c|.   51,887 live variables with a coefficient, 81,976 vanish.
   leaf:   terms without event 0.486382 |c|, same context 0.003997 |c|, two contexts 0.020224 |c|, together 0.510603 |c|.   94,764 live, 50,893 vanish.
In the case "leaf" 0.469 of the 0.511 are exact values and not estimates: four moments of t_i without edges are equal to 1 (0.394), the moment of adjacent pairs is 1/10 (0.075).
Control of the summation: on four graphs that satisfy all facts (two with a leaf), with positive Gram matrices, 388 random coefficient vectors v with the signs of x (all variables, one kind, one type): the bound is never below
the true value; for v = number of orientations of the type, value and bound are both exactly 1.
Time 16 s and 28 s, 270 MB.  0 <= S(x) < 0 in both cases, a contradiction.

### 2.5 What is needed

The certificates give free weights to everything that belongs to an excluded type, so every exclusion matters. Leftover/|c| if one ingredient is dropped:
   noleaf: without (6): 19,619.   leaf: without R1: 333,591; R2: 7,974; R3: 6,457; R4: 14,852; without the zeros "no triangle": 18,084; without <S|f_i> = p_i: 1.82.
The write-up should therefore state Lemma 1 with all its rules, or say that the program derives these zeros from the rows.

## 3. Attack

### 3.1 Models with a known solution (fuzz.py)

Random small models of the official format (equations, inequalities, Gram blocks of integer vectors, frequencies, an edge average, false rows on a refused line) with a known rational solution x, and random certificates. The
official functions must never contradict x: 6,000 models, 28,121 zeros, 40,463 intervals, 311 exclusions by counting, 15,693 complete checks, no error, no certificate accepted, and c ONE + e was never below
ONE S(x). The test has power: 13 deliberately broken versions of checkE.py (factor 2 missing, sign not tested, rounding inwards, Gram bound too small, wrong rules in vanish, refused rows admitted, ...) are all detected (fuzz_all.log).

### 3.2 Mutations of the certificates (mutate.py, official check on the stored rows)

Refused with an exception, as they must be: negative multiplier of an inequality; float, bool or string as multiplier; each of the refused lines, also addressed by a negative index; refused blocks; row number out of range or not an
integer; the row "some event is a leaf" in the case noleaf; factor too small, with an additional row, as full square matrix, with a float entry, moved to a block of another size; in the counting part a
negative multiplier, a refused row, a changed sign, a missing row.
No conclusion (the bound is positive): empty certificate (0); changed sign of single equations, doubled weight of single inequalities, heaviest inequality moved to another row, factors of two blocks exchanged, one live entry of a factor
doubled or with changed sign, one of the three parts removed (45 to 7,400,000 times |c|).
Accepted, and rightly so, since they are valid certificates: all signs of a factor changed; everything multiplied by 3 and 9; every entry of every factor changed by +-1 (ratio unchanged to four digits); a row number written as "05" or as -1 for the
last row; an additional unknown section. 52 tests for leaf, 47 for noleaf, no unexpected result. myverify.py refuses in addition negative or non-canonical row numbers and lines without a referee.
A wrong certificate cannot pass by section 1: whatever is accepted is a proof that the non-refused rows have no common solution. The risk lies in the rows.

## 4. Comparison with the audit of the other author (search/audit30/arithmetic.py, INTEGER.md), read after my program was finished

   same certificates (SHA-256), same constants, same numbers of rows: 9,678 / 48,859 / 7,307 and 16,630 / 91,571 / 13,068, the same 25 types from the counting part.
   leftover/|c|:            checkE.py    audit30     myverify.py
     noleaf                 0.764607     0.801573    0.053471
     leaf                   0.297501     0.318218    0.510603
checkE.py and audit30 both use zero propagation and intervals from all permitted rows; the third column is independent of both.

## 5. Remarks for the authors

1. State that the official check uses all non-refused rows, and add the five lines of 1.8 to the list of used lines; or cite myverify.py, for which the list of 140 lines is complete.
2. The words "not used" for rootwords.py:root:161 (part "words") should be corrected.
3. countcert.py (floating-point linear program, then rounding) only produces the counting part. Nothing in the proof depends on it.
4. checkE.check accepts row numbers in any form that int() accepts. Harmless, see 3.2. It should also assert that the coefficients of the rows are of type int; they are (1.5).
5. degree30 also contains a file verify.py. It does not disturb the command "python verify.py", but "import verify" after "import elem" finds the wrong one.

## 6. Files (all scripts run as they are, in this order)

compact.py               stored rows to arrays (model.npz, model.json)
mytypes.py, apriori.py   Lemma 1 and the table of 2.3
wsum.py, myverify.py     exact weighted sum; THE VERIFICATION: python3 myverify.py noleaf leaf (45 s, 270 MB, exit code 0 if both are confirmed; myverify.log)
ablation.py              2.5 and malformed input to myverify.py
test_types.py, test_psd.py, test_bounds.py, test_identities.py, test_leftover.py      controls of 2.2, 2.3 and 2.4
official.py, official_without.py, refused.py, five_lines.py, test_integers.py         official functions on the stored rows; 1.5, 1.6, 1.8
closure.py, zeros.py     my own propagation of zeros on the rows: the same 100,512 and 57,932 zeros as the official program, 57,918 without the five lines of 1.8, and the lists of Lemma 1 (zeros.log)
fuzz.py, mutate.py       3.1, 3.2
