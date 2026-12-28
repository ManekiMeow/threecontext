# Exchange of partners, walks and wedges

Referee report for swapped.py, swapped_twice.py, pathcov.py and wedges.py: 23 code lines, 7,560 rows (302 equations, 4,783 inequalities, 2,475 Gram blocks).

**Result.** All 23 lines are valid for every genuine realization. No error was found. Sections 1 and 2 fix the notation and the list of pair types, sections 3 to 6 give every statement with its proof,
section 7 says how the statements were confirmed, section 8 treats the special cases, section 9 lists what was not tested or rests on trust.


## 1. Notation and basic facts

(A,B,C) runs over the six orders of the three contexts. t_i = 10 p_i, X_ij = 10 <f_i|f_j> (a complex number), z_ij = |<g_i|g_j>|^2. Since f_i = g_i <g_i|psi>, |X_ij|^2 = t_i t_j z_ij.
Neighbours are taken in the completed graph. For an event i and a context X that does not contain i: N_X(i) is the set of neighbours of i in X, d_X(i) their number,
S_X(i) = sum of f_y over y in N_X(i). For i in A, d(i) = (d_B(i), d_C(i)); d' denotes the reversed pair of d. m_X(i,j) is the number of common neighbours of i and j in X. "Class" means a condition on degrees and numbers of common neighbours.

For an expression H(A,B,C) let << H >> = (1/60) * (sum of H over the six orders). Two consequences:

- (N) << 10 >> = 1 and << sum over i in A of t_i >> = 1, because the p_i of a context sum to 1.
- (E) << H(A,B,C) >> does not change if the names A, B, C are permuted in H, or if the names of the summation variables are changed.

The variables of the model are averages over the events i of A and one partner. Sums over partners are 9 times an average for partners j != i in A and 10 times an average for partners j in B (adjacent or not). This is where the factors
9 and 10 of the rows come from; below, everything is written with sums.

Facts used throughout:

- (Z) <g_i|g_j> = 0 for two events of one context and for non-adjacent events of different contexts.
- (R) For every context X without i: sum over j in N_X(i) of <f_i|f_j> = <f_i|psi> = p_i. So the X_ij, j in N_X(i), sum to t_i.
- (S) For j not in X: <g_j|S_X(i)> = sum over the common neighbours y of i and j in X of <g_j|f_y>. It is 0 if there are none, and <g_i|S_X(i)> = <g_i|psi>.
- (P) P_X f_i = sum over y in N_X(i) of g_y <g_y|f_i>, and |P_X f_i|^2 = p_i * (sum over y in N_X(i) of z_iy).
- (O) There is no triangle, so events of N_B(i) and N_C(i) are not adjacent: N_B(i) and N_C(i) together are orthonormal.
- (L) For complex u_1, ..., u_m: sum |u_y|^2 - |sum u_y|^2 / m = (1/m) * (sum over y < y' of |u_y - u_y'|^2) >= 0, with equality for m = 1.

A Gram block is proved by naming vectors: the real part of a Gram matrix is positive semidefinite, and so is every sum of such matrices with nonnegative weights.


## 2. The pair types

The type of a pair (i,j) consists of the contexts of i and j, whether they are adjacent, and for every context the numbers of events (other than i and j) that are adjacent to i only, to j only, to both. The model has variables for the 13,406 types
(4,924 up to exchange of i and j and of the two other contexts) that satisfy the conditions below. A sum over all pairs of a class is therefore written as a sum over the listed types of the class. This is correct because every pair of a genuine
realization satisfies the conditions; call this (T). Numbers "fact n" refer to section B of conditions.txt.

By facts 4 and 6 there is at most one event per context with a single neighbour in some other context, and an event x whose only neighbour in a context is y has p_x < p_y (3.83a).
Fact 7 says: c in C is adjacent to i in A if and only if c has no neighbour in N_B(i). All three facts hold for the support graph and pass to the completed graph, which has more edges, still no triangle, and is maximal.

- Degrees: d_B(i) + d_C(i) <= 10, because the d_B(i) events of N_B(i) have at least d_B(i) neighbours in C (fact 6, Hall form), all outside N_C(i).
- The degree pair (1,1) does not occur. Let N_B(i) = {y}, N_C(i) = {z}. By fact 7, N_B(z) = B - {y}. An event a of A adjacent to z has no neighbour in N_B(z), so N_B(a) = {y}. There is only one event of A with a single neighbour, so a = i and
  N_A(z) = {i}. Then i and z are each other's only neighbours and p_i < p_z < p_i.
- i, j in A: N_B(i) != N_B(j) and N_C(i) != N_C(j) (fact 2). N_B(i) is contained in N_B(j) if and only if N_C(j) is contained in N_C(i) (fact 7). The common neighbours in C are at most 10 - |N_B(i) u N_B(j)| (Hall), and the same with B and C exchanged.
  At most one of i, j has a single neighbour somewhere.
- i in A, j in B not adjacent: there is a common neighbour in C (fact 7), and m_C(i,j) <= 10 - d_B(i), m_C(i,j) <= 10 - d_A(j) (Hall).
- i in A, j in B adjacent: no common neighbour. Not both N_B(i) = {j} and N_A(j) = {i} (else p_i < p_j < p_i). If N_B(i) = {j}, then N_C(i) = C - N_C(j) (fact 7), and the same with i and j exchanged.

complete.py enumerates all types with these properties: 13,406, exactly the types of the model, none missing and none in excess.

Remark (not needed): the degree pair (1,2) cannot occur either, although the model keeps it. If N_B(i) = {y} and N_C(i) = {z,z'}, then N_C(y) = C - {z,z'}. Another event a of A adjacent to y would have its neighbours in C among z, z'; a is not the
event of A with a single neighbour (that is i), so N_C(a) = N_C(i), against fact 2. So N_A(y) = {i}, and i and y are each other's only neighbours, a contradiction as before.

**Degree cap** (used in pathcov.py:28 and :35 only). t_i <= cap(d(i)), where cap(a,b) is the maximum of 10 / (1/x + 1/y + 1/(1-x-y)) for (a-1)/9 <= x <= a/9, (b-1)/9 <= y <= b/9, and 2/5 for min(a,b) = 1, max(a,b) < 9. Proof: let x, y be the total
probabilities of N_B(i), N_C(i). S_B(i), S_C(i) and psi - S_B(i) - S_C(i) are orthogonal by (O) with squared norms x, y, 1-x-y, and their products with g_i are s, s, -s with s = <g_i|psi>. Bessel's inequality gives p_i (1/x + 1/y + 1/(1-x-y)) <= 1.
The ranges follow from fact 1 (x is at most a/9, and 1-x is at most (10-a)/9), the value 2/5 from fact 4. The 44 values of the model were recomputed as exact maxima; all agree.


## 3. swapped.py: from the neighbours of i to a partner j

Pairs of two kinds: (0) i, j in A, j != i, X = B; (1) i in A, j in B, adjacent or not, X = C. Put k = d_X(j), m = m_X(i,j) and c = <g_j|S_X(i)>. The class q of a pair consists of
the degrees h of j (kind 0: (d_B(j), d_C(j)), kind 1: d_C(j)), the numbers of common neighbours (kind 0: (m_B, m_C), kind 1: m_C), and for each of d_B(i), d_C(i) whether it is at most 3 or at least 4.
For a class q, all sums over the pairs of the class:

    T(q) = << sum t_j >>,   R(q) = << sum 10 Re <f_j|S_X(i)> >>,   V(q) = << sum 10 |<g_j|S_X(i)>|^2 >>,
    kind 0 also:   R'(q) = << sum 10 Re <f_j|S_C(i)> >>,   V'(q) = << sum 10 |<g_j|S_C(i)>|^2 >>,   M(q) = << sum 10 Re( conj(<g_j|S_B(i)>) <g_j|S_C(i)> ) >>.

By (E) with B and C exchanged, V'(q) = V(q') for the class q' with all pairs of numbers reversed. (The rows of 77 and 83 are stored divided by 9 or 10, which changes nothing.)

**G swapped.py:77.** For every class q the matrix [T, R, R'; R, V, M; R', M, V'] (kind 1: [T, R; R, V]) is positive semidefinite. Rows of a context without common neighbours are left out.

Proof. It is << sum over the class of 10 Re Gram( f_j, P_j S_B(i), P_j S_C(i) ) >> with P_j = |g_j><g_j| (kind 1: f_j, P_j S_C(i)): |f_j|^2 = p_j, <f_j|P_j S> = <f_j|S>, <P_j S|P_j S'> = conj(<g_j|S>) <g_j|S'>.
By (S), P_j S_X(i) = 0 if there is no common neighbour in X, so the row that is left out is zero.

**E swapped.py:83.** V(q) = T(q) for every class q with k = m.

Proof. All neighbours of j in X are neighbours of i, so by (S) <g_j|S_X(i)> = sum over y in N_X(j) of <g_j|f_y> = <g_j|psi>, and |<g_j|psi>|^2 = p_j.

**I swapped.py:90.** For every kind and every value h of the degrees of j

    << sum over edges {y,j}, y in X, j with degrees h, of n(y) t_y z_yj >>  -  sum over the classes q with these h and m >= 1 of V(q)/m  >=  0,

where n(y) = d_A(y) - 1 for kind 0 (y in B, j in A) and n(y) = d_A(y) for kind 1 (y in C, j in B). The row is stored multiplied by 2520, a multiple of every m.

Proof. For a pair (i,j) with m >= 1 let u_y = <g_j|f_y> for the m common neighbours y. Then 10|u_y|^2 = t_y z_yj, sum of the u_y = c by (S), and by (L)
sum over y of t_y z_yj - 10|c|^2/m = (10/m) * (sum over y < y' of |u_y - u_y'|^2) >= 0. Sum over all pairs with j of degrees h. A fixed edge {y,j} is used once for every i in A adjacent to y with i != j. For kind 0, j itself is one of the d_A(y) neighbours of y in A;
for kind 1, j is not in A. This is n(y).

**I swapped.py:91.** For every kind and every h

    << sum over edges {y,j}, y in X, j with degrees h, of (10 - d_A(y)) t_y z_yj >>  -  sum over the classes q with these h and m < k of (T(q) - 2 R(q) + V(q))/(k-m)  >=  0.

Proof. The same with the k - m neighbours y of j in X that are not adjacent to i. Now the sum of the u_y is <g_j|psi> - c, because the u_y of all neighbours of j in X sum to <g_j|psi>. Its squared modulus is p_j - 2 Re( conj(<g_j|psi>) c ) + |c|^2 = p_j - 2 Re <f_j|S_X(i)> + |c|^2,
as <f_j|S> = conj(<g_j|psi>) <g_j|S>. A fixed edge {y,j} is used once for every i in A that is not adjacent to y; i = j never occurs, because j is adjacent to y. This gives 10 - d_A(y).
For kind 1 adjacent pairs i, j are included; they have m = 0, c = 0 and use all k neighbours.

**E swapped.py:89.** Three equations:

    (A)  1 + << sum over i != j in A of 10 |<g_j|S_B(i)>|^2 >>  =  << sum over i in A, j in N_B(i) of d_B(i) t_i z_ij >>  +  << sum over i != j in A of m_B(i,j) 10 Re <f_j|P_B f_i> >>
    (B)  1 + << sum over i != j in A of 10 Re( conj(<g_j|S_B(i)>) <g_j|S_C(i)> ) >>  =  << sum over i in A, j in B not adjacent of m_C(i,j) 10 Re <f_j|P_C f_i> >>
    (C)  << sum over i in A, j in B of 10 |<g_j|S_C(i)>|^2 >>  =  << sum over i in A, j in N_B(i) of d_C(i) t_i z_ij >>  +  << sum over i != j in A of m_B(i,j) 10 Re <f_j|P_C f_i> >>

Proof. Fix an order and compute one sum in two ways.
(A) s = 10 * (sum over i in A of |P_A S_B(i)|^2). First, P_A is the sum of the |g_j><g_j| over j in A, so s is the sum over all i, j in A of 10|<g_j|S_B(i)>|^2; the terms j = i are 10|<g_i|psi>|^2 = t_i and give 1 in << >> by (N). Second, S_B(i) is the sum of the f_y, y in N_B(i), so
s = sum over y, y' in B of m_A(y,y') 10 Re <f_y|P_A f_y'> with m_A(y,y) = d_A(y). For y = y', 10 <f_y|P_A f_y> = sum over i in N_A(y) of t_y z_yi. Exchange the names A and B by (E).
(B) s = 10 Re( sum over i in A of <S_B(i)|P_A S_C(i)> ). First: the sum over i, j in A of 10 Re( conj(<g_j|S_B(i)>) <g_j|S_C(i)> ); the terms j = i are t_i. Second: the sum over y in B, y' in C of m_A(y,y') 10 Re <f_y|P_A f_y'>, where m_A(y,y') = 0 for adjacent y, y'. Rename (B,C,A) as (A,B,C).
(C) s = 10 * (sum over i in A of |P_B S_C(i)|^2). First: the sum over i in A, j in B of 10|<g_j|S_C(i)>|^2; no term j = i occurs, so there is no constant, and adjacent pairs contribute 0. Second: the sum over y, y' in C of m_A(y,y') 10 Re <f_y|P_B f_y'>. For y = y' this is
d_A(y) * (sum over j in N_B(y) of t_y z_yj); rename (C,B,A) as (A,B,C). For y != y' rename (C,A,B) as (A,B,C).


## 4. swapped_twice.py

**E swapped_twice.py:43.**

    << sum over i != j in A of m_B(i,j) 10 Re <f_j|P_C f_i> >>  +  << sum over i in A, j in N_B(i) of d_C(i) t_i z_ij >>  =  << sum over i in A, j in N_B(i) of 10 Re <S_B(i)|P_C f_j> >>

Proof. The f_j, j in N_B(i), sum to S_B(i), so the right side is << sum over i of 10 |P_C S_B(i)|^2 >>. Exchange B and C: it is << sum over i of 10 |P_B S_C(i)|^2 >>, the sum s of (C), and the left side is the second expression for s.

**G swapped_twice.py:42.** For every degree pair d the following matrix is positive semidefinite. Its rows belong to v = P_C S_B(i), w = P_C P_B f_i and, for every class K = (m, e) with m = m_B(i,j) and e = min(4, d_B(j)), to F_K(i) = sum of f_j over the events j of C that are not adjacent to i and have class K.
The entries are << sum over i in A with d(i) = d of 10 Re <.|.> >>, written as

    <v|v> = sum over j in N_B(i) of <S_B(i)|P_C f_j>,   <v|F_K> = sum over j in K of <S_B(i)|f_j>,   <w|F_K> = sum over j in K of <P_B f_i|f_j>,   <F_K|F_K> = sum over j in K of p_j,   <F_K|F_K'> = 0,

and <v|w>, <w|w> are variables of their own.

Proof. The matrix is an average of Gram matrices with weight 10. The f_j with j in C are orthogonal to each other and lie in the span of C, so P_C can be dropped in the products with F_K, and different classes are orthogonal. In the code the entries with F_K are taken from the pairs (i,j) with i in A, j in B
and third context C, where i has degree pair d'; by (E) with B and C exchanged this is the same sum.


## 5. pathcov.py: two edges with a common centre

T = (d,e) denotes a type of edge: i in A, j in N_B(i), d(i) = d and (d_A(j), d_C(j)) = e. Sums over T are over all such i, j. The rows of 28 and 30 are stored divided by 10.

**G pathcov.py:30.** For every edge type, [ << sum 1 >>, << sum Re X_ij >> ; << sum Re X_ij >>, << sum |X_ij|^2 >> ] is positive semidefinite.

Proof. Re( conj(1) * X_ij ) etc.: it is the sum of the real parts of the Gram matrices of the complex numbers 1 and X_ij.

**I pathcov.py:28.** If cap(d) = a/b, then << sum over T of (a t_j z_ij - b |X_ij|^2) >> >= 0.

Proof. |X_ij|^2 = t_i t_j z_ij, so the summand is t_j z_ij (a - b t_i), and t_i <= a/b. (Both orientations of an edge type give a row, each with the cap of its first event.)

**I pathcov.py:35.** For every degree pair d with cap(d) = a/b, with sums over i in A, d(i) = d, and D_i = d_B(i) * (sum over j in N_B(i) of |X_ij|^2) - t_i^2:

    first row:   << sum over i of D_i >> >= 0
    second row:  << sum over i of [ a ( d_B(i) * (sum over j in N_B(i) of t_j z_ij) - t_i ) - b D_i ] >> >= 0

Proof. By (R) the d_B(i) numbers X_ij sum to t_i, so D_i = sum over j < j' of |X_ij - X_ij'|^2 >= 0 by (L). Since |X_ij|^2 = t_i t_j z_ij, the first bracket is D_i / t_i, and the summand of the second row is (a - b t_i) D_i / t_i >= 0.

**G pathcov.py:63.** Paths i - y - j with i in A, j in B, y in C; then i and j are not adjacent. The class K of the path consists of the unordered pair of the degree pairs (d_B(i), d_C(i)) and (d_A(j), d_C(j)), each number replaced by min(4, .), and of m = m_C(i,j).
For every class the matrix with the rows 1, x, c is positive semidefinite, where all sums are over the paths of the class (y runs over the m common neighbours of i and j in C):

    1.1: << sum 1 >>,  1.x: << sum (Re X_iy + Re X_jy) >>,  1.c: << sum t_y >>,  x.x: << sum ( |X_iy|^2 + |X_jy|^2 + 2 Re X_iy Re X_jy ) >>,  x.c: << sum t_y (Re X_iy + Re X_jy) >>,  c.c: << sum t_y^2 >>

Proof. It is the sum over the paths of the Gram matrices of three vectors in R^3: (1,0,0), (Re X_iy + Re X_jy, Im X_iy, Im X_jy), (t_y,0,0).

**G pathcov.py:71.** The sums of x.x, x.c, c.c over all classes K are

    x.x:  2 << sum over i in A of d_C(i) * (sum over j in N_B(i) of |X_ij|^2) >> + 2 << sum over i in A of t_i^2 >>,    x.c:  2 << sum over i in A of d_C(i) t_i^2 >>,    c.c:  << sum over i in A of d_B(i) d_C(i) t_i^2 >>.

The block of the model is the 2 x 2 matrix of the differences (right side minus sum over the classes) and is therefore the zero matrix.

Proof. Every path is in exactly one class. Fix the centre y in C and sum over i in N_A(y), j in N_B(y); every such pair is a path. With (R), the sum over i of Re X_iy is t_y, and the same for j. So the sum of |X_iy|^2 + |X_jy|^2 is d_B(y) * (sum over i of |X_iy|^2) + d_A(y) * (sum over j of |X_jy|^2),
the sum of 2 Re X_iy Re X_jy is 2 t_y^2, the sum of t_y (Re X_iy + Re X_jy) is (d_A(y) + d_B(y)) t_y^2, and the sum of t_y^2 is d_A(y) d_B(y) t_y^2. Rename (C,A,B) as (A,B,C) and use (E) with B and C exchanged to combine the two halves of the first and of the second expression.


## 6. wedges.py: squared overlaps around a centre

The class of a neighbour j of the centre i depends on c = its degree towards the context of i and o = its degree towards the third context: class 0 if c <= 2; otherwise 1 if o <= 2; otherwise 2 if c = o = 3; otherwise 3 if c = 3; otherwise 4.
For i in A let z^B_a(i) be the sum of z_ij over the j in N_B(i) of class a, z^C_a(i) the same for C, q_B(i) = sum over j in N_B(i) of z_ij and q_C(i) likewise. T = (d,e) is an edge type as in section 5. The rows of 57, 60, 63 are stored divided by 10.

**G wedges.py:57.** For every edge type, << sum over T of v v^T >> with the real vector v = (1, t_i, t_j, z_ij) is positive semidefinite. Proof. Clear.

**I wedges.py:60.** << sum over T of (10 t_i - 9 t_i^2) >> >= 0, and the same for t_j. Proof. t (10 - 9 t) >= 0 because 0 < t <= 10/9 (fact 1).

**I wedges.py:63.** << sum over T of (z_ij - z_ij^2) >> >= 0. Proof. 0 <= z_ij <= 1 by the Cauchy-Schwarz inequality.

**E wedges.py:70.** For every d: the sum over all e of << sum over (d,e) of t_i^2 >> is d_B * << sum over i in A, d(i) = d, of t_i^2 >>. Proof. Every i with d(i) = d has d_B neighbours in B.

**E wedges.py:82.** For every d, with sums over i in A, d(i) = d: << sum q_B^2 >> = sum over all classes a, b of << sum z^B_a z^B_b >>, and << sum q_B q_C >> = sum over all a, b of << sum z^B_a z^C_b >>. Proof. q_B is the sum of the z^B_a, q_C the sum of the z^C_b.

**I wedges.py:80.** << sum over i in A, d(i) = d, of z^B_a z^B_b >> >= 0 and << sum of z^B_a z^C_b >> >= 0. Proof. All factors are nonnegative.

**I wedges.py:85.** For every d and a: << sum over i in A, d(i) = d, of ( z^B_a - (sum over b of z^B_a z^B_b) - (sum over b of z^B_a z^C_b) ) >> >= 0.

Proof. The summand is z^B_a (1 - q_B - q_C), and q_B + q_C <= |g_i|^2 = 1 by Bessel's inequality for the orthonormal set N_B(i) u N_C(i), see (O).

**I wedges.py:90.** For every d and a: << sum over i in A, d(i) = d, of ( (z^B_a)^2 - (sum over j in N_B(i) of class a of z_ij^2) ) >> >= 0. Proof. The summand is twice the sum of the products z_ij z_ij' over the pairs j < j' of class a.

**G wedges.py:101.** For every d (one of d, d' is enough by (E)): << sum over i in A, d(i) = d, of v v^T >> with the real vector v = (1, t_i, z^B_a(i) for the occurring classes a, z^C_a(i) for the occurring classes a) is positive semidefinite. Proof. Clear. The entries with 1 or t_i and z^B_a, for example
<< sum over i of t_i z^B_a >> = << sum over i in A, j in N_B(i) of class a, of t_i z_ij >>, are sums over edges; for z^C_a exchange B and C.

**I wedges.py:132 and E wedges.py:130.** Kind 0: i, j in A, j != i, X = B. Kind 1: i in A, j in B, X = C. Let i have class a and j class b as neighbours of an event of X. For every kind and all a <= b

    W - << sum over the pairs (i,j) of these classes with m = m_X(i,j) >= 1 of |<g_j|P_X g_i>|^2 / m >>  >=  0,

    kind 0:  W = << sum over y in A of z^B_a(y) z^B_b(y) >>, minus << sum over y in A, i in N_B(y) of class a, of z_yi^2 >> if a = b;       kind 1:  W = << sum over y in A of z^B_a(y) z^C_b(y) >>.

Line 130 is the case that all occurring m are 1, where equality holds: kind 0, a = b = 0. The rows are stored multiplied by the least common multiple of the occurring m.

Proof. For a pair (i,j) let u_y = <g_j|g_y><g_y|g_i> for the m common neighbours y in X. Their sum is <g_j|P_X g_i> by (Z), and |u_y|^2 = z_iy z_jy. By (L), sum over y of z_iy z_jy - |<g_j|P_X g_i>|^2/m = (1/m) * (sum over y < y' of |u_y - u_y'|^2) >= 0, with equality for m = 1.
Sum over the ordered pairs (i,j) with i of class a and j of class b. The sum of z_iy z_jy over all pairs and all common neighbours is read from the centre y: for a fixed y in X the neighbours i of class a and j of class b give the product of the two sums of overlaps. For kind 0 both are in the same context, and for a = b
the terms i = j have to be subtracted; for kind 1 they are in different contexts. Rename the context X of the centre as A. For a = b both sides count the ordered pairs (i,j) and (j,i). The rows with a > b are the same by exchange of i and j.
Equality case: for kind 0 and a = b = 0 both events have at most two neighbours in B. Two common neighbours would mean N_B(i) = N_B(j), which fact 2 excludes, so m = 1 for all pairs.


## 7. How the statements were confirmed

- **Symbolically (symbolic.py).** Every stored row was rebuilt from the statements of sections 3 to 6, coefficient by coefficient, for all 13,406 pair types. All 7,560 rows agree, and every class occurs exactly once.
- **Numerically (compare.py, witness.py).** The statements, computed directly from the vectors f_i and the graph, were compared with the stored rows on 840 formal configurations with complex inner products (406 stored graphs without
  and 7 + 418 graphs with single-neighbour events, 9 more without), and on 419 configurations in which a sixth of the overlaps of adjacent events is zero. No deviation; largest relative difference 1.5e-14.
- **Planted pair types (planted2.py).** 535 further triangle-free graphs contain pair types or pairs of neighbours that none of the graphs above shows. No deviation. (A first version, planted.py, reported deviations in lines 90 and 91 of
  swapped.py. These rows also sum over edges, and the planted graphs contain edge types outside the list; the test did not skip the rows concerned. With the corrected rule nothing deviates.)
- **Signs (positive.py).** On 22 graphs of genuine paradoxes (H33, blow-ups, the certified graphs with contexts (10,11,29) and (11,11,16), each with its support graph and with a maximal completion; lines without a count of ten) every
  inequality holds and every matrix is positive semidefinite up to 1e-16.
- **Control of the tests (mutate.py).** 33 deliberate errors in the four modules (wrong factor, wrong context, wrong class, lost term) were all noticed.


## 8. Special cases

- *Ordered and unordered pairs.* All sums run over ordered pairs (i,j). In wedges.py:132 with a = b both sides contain (i,j) and (j,i); the terms i = j are subtracted. In pathcov.py:63 the two ends are in different contexts, so each path is counted once.
- *Events with a single neighbour.* If N_X(i) = {y}, then S_X(i) = f_y and (S), (P), (L) hold with one term. In swapped.py:83 such a j has k = m = 1 as soon as it shares its neighbour with i.
- *No common neighbour.* The row or term is zero and is left out (swapped.py:77, 90; wedges.py:130, 132).
- *Pooled classes.* Degrees are pooled (at most 3 or at least 4 in swapped.py, min(4, .) in swapped_twice.py:42 and pathcov.py:63). The numbers m and k that occur as divisors or in "k = m" are never pooled.
- *Orthogonal neighbours.* Neighbours of the completed graph may be orthogonal. The proofs use only that non-neighbours are orthogonal.


## 9. Not tested, and taken over from elsewhere

- On admissible graphs 501 rows were never met with a nonzero value: 361 belong to the degree pair (1,2), which cannot occur (remark in section 2), 15 are identically zero, 125 belong to rare classes. Nearly all of these were met on the planted graphs;
  the symbolic comparison covers all of them.
- Taken over: facts 1, 2, 4, 6 (Hall form) and 7 of section B, and the bound 2/5 for 10 p of an event with a single neighbour (fact 4).

