# Review, part "types": the list of pair types and the rows that count

Result: all thirteen code lines are valid, given facts 1 to 7 of section 3 of ../14-ten-ten-ten.md (each statement names the facts it uses). The list of pair
types is complete: every pair of events of a genuine realization has a type in the list (Theorem 2). No error found. Remarks that do not matter for the proof
are in section 7.

Everything below refers to the completed graph G: triangle-free, with edges only between different contexts, and maximal with these two properties. It contains
the support graph (pairs with nonzero overlap).

## 0. Notation

- s_i = <psi|g_i>, chosen positive; f_i = s_i g_i, p_i = s_i^2 = |f_i|^2. [u,v] = Re <u|v>.
- N_X(i) = set of neighbours of i in the context X, d_X(i) = |N_X(i)|. For a set S of events of one context f_S = sum of f_s, p(S) = sum of p_s over s in S.
  P_X = projection onto the span of the context X, P_S = projection onto the span of the g_s, s in S.
- "Order" = one of the six orders (A,B,C) of the three contexts. The class of i in A is the ordered pair (d_B(i), d_C(i)).
- E[h] = (1/60) sum over the six orders and the ten i in A of h. 1_d = 1 if the class of i is d, else 0. w stands for one of the two weights 1 and 10 p_i.
- An ordered pair (i,j), i in A, j in A different from i, has weight 1/540; an ordered pair with j in B has weight 1/600. So the nine
  partners j in A of a fixed root i have together the weight 9/540 = 1/60, and so have the ten partners in B: 10/600 = 1/60. This is the weight of the root.
- Leaf: an event with exactly one neighbour in at least one of the two other contexts.

Type (name) of an ordered pair (i,j), i in A, j in A or B: the information "same context / different contexts, adjacent or not" and for every context X the three numbers
   l_X = |N_X(i) minus N_X(j)|,  r_X = |N_X(j) minus N_X(i)|,  m_X = |N_X(i) and N_X(j)|,    where i and j themselves are not counted.
For a name q the model has the frequency r(q) = total weight of the ordered pairs (in all six orders) with name q, and the entries
   g_q(u,v) = sum over these pairs of weight * 10 [u,v]
for the vectors psi, f_i, f_j, f_S (S one of the classes "adjacent to i only, to j only, to both" of one context) and P_S f_i, P_S f_j (S a class in a context
without i and j).

Elementary identities, used everywhere:
 (I1) [f_S,psi] = |f_S|^2 = p(S); events of one context are orthogonal.
 (I2) P_X f_i = P_S f_i for S = N_X(i), X not the context of i: the other events of X are orthogonal to f_i. If X splits into classes, P_X is the sum of the P_S.
 (I3) If there is no edge between S in X and T in Y, X different from Y, then every vector of span(S) is orthogonal to every vector of span(T). By triangle-freeness this
      applies to S = N_B(i), T = N_C(i).
 (I4) The sum of f_y over y in X is psi, and P_X psi = psi.

## 1. Properties of the completed graph

**Lemma 1.** Let X, Y, Z be the three contexts in any order.
 (a) Every event has at least one neighbour in each of the two other contexts.
 (b) Two events i, j of X are joined by a path i - y - z - j in G with y, z in the two other contexts (in one of the two orders), and N_Y(i) differs from N_Y(j).
 (c) Every s events of X have in Y more than s neighbours if 2 <= s <= 8, at least s if s = 1, 9, and ten if s = 10.
 (d) Let S in X and T in Y be nonempty without any edge between S and T. Then |S| + |T| <= 9, or one of S, T has one and the other nine elements.
 (e) Every context has at most one leaf. If y is the only neighbour of x in Y, then p_x < p_y, p_x <= 1/25, 4 p_x + 9 p_y <= 1 and 625 p_x + 495 p_y <= 64.
 (f) Two adjacent events x in X, y in Y are not the only neighbours of each other in Y and X.
 (g) No event has exactly one neighbour in both other contexts.
 (h) If y is the only neighbour of x in Y, then N_Z(x) = Z minus N_Z(y); in particular d_Z(x) = 10 - d_Z(y).
 (i) d_Y(x) + d_Z(x) <= 9, or {d_Y(x), d_Z(x)} = {1,9}.

Proof. (a) s_x = sum over y in Y of <psi|g_y><g_y|g_x> is not zero, so x has a neighbour in Y already in the support.
(b) The path exists in the support (fact 2), hence in G. Suppose N_Y(i) = N_Y(j) and let i - u - v - j be such a path. If u is in Y, then u is adjacent to j as well and
u, v, j is a triangle; if v is in Y, then v is adjacent to i and i, u, v is a triangle.
(c) Fact 6 holds in the support, and neighbourhoods only grow when edges are added. For s = 10 use (a) for the events of Y.
(d) The events of S have all their Y-neighbours outside T, so by (c) 10 - |T| >= |S|, with > if 2 <= |S| <= 8; the same with S and T exchanged. |S| = 10 would give T
empty. So |S| + |T| <= 9 if one of the two sizes lies between 2 and 8. Otherwise both are 1 or 9, and 9 + 9 violates |S| + |T| <= 10.
(e) By (a) the only neighbour in G is also the only neighbour in the support, so fact 4 applies: p_x <= phi(p_y) with phi(t) = t(1-9t)/(1-5t) < t, phi <= 1/25, and a
context has at most one leaf (a leaf has 1 - 9 p_x >= 16/25, and these numbers add up to 10 - 9 = 1 over a context). phi(t) = 9t/5 + 4/25 - (4/25)/(1-5t) is concave for
t < 1/5, so it lies below its tangents. phi'(t) = (1-3t)(1-15t)/(1-5t)^2. At t = 1/9: value 0, slope -9/4, so p_x <= (1 - 9 p_y)/4. At t = 4/45: value 4/125, slope
-99/125, so p_x <= 4/125 + (99/125)(4/45) - (99/125) p_y = 64/625 - (99/125) p_y.
(f) By (e) p_x < p_y < p_x.
(g) Let N_Y(x) = {y}, N_Z(x) = {z}. y and z are not adjacent (triangle with x). Every y' in Y other than y is not adjacent to x, so by maximality it has a common neighbour
with x in Z, that is, y' is adjacent to z. So z is adjacent to nine events of Y. They see nothing in N_X(z) (triangle), so |N_X(z)| <= 1 by (d), N_X(z) = {x}. Now x and z
are the only neighbours of each other, against (f).
(h) A neighbour z of x in Z is not adjacent to y (triangle). If z in Z is not adjacent to x, then x and z have a common neighbour in Y by maximality, which is y.
(i) is (d) for S = N_Y(x), T = N_Z(x), which are nonempty by (a) and have no edge between them (triangle). QED

## 2. The list of pair types

For s, t >= 0 write Z(s,t) for the statement: s = 0 or t = 0 or s + t <= 9 or {s,t} = {1,9}. By Lemma 1(d), Z(|S|,|T|) holds whenever there is no edge between S and T.

**Theorem 2.** Let i be an event of A and j another event.
(1) j in A. With l, r, m as above, u_X = l_X + r_X + m_X, and X = B, C:
  (S1) l_X + m_X >= 1, r_X + m_X >= 1, 3 <= u_X <= 10;
  (S2) l_B > 0 if and only if r_C > 0;  r_B > 0 if and only if l_C > 0;
  (S3) l_B r_C > 0 or r_B l_C > 0;
  (S4) Z(l_B+m_B, l_C+m_C), Z(r_B+m_B, r_C+m_C), Z(m_B, u_C), Z(u_B, m_C);
  (S5) i and j are not both leaves: not both min(l_B+m_B, l_C+m_C) = 1 and min(r_B+m_B, r_C+m_C) = 1;
  (S6) (l_B+m_B, l_C+m_C) and (r_B+m_B, r_C+m_C) are not (1,1).
(2) j in B, not adjacent to i. Let a = d_A(j), b = d_B(i), and l, r, m the numbers for C:
  (N1) 1 <= a, b <= 9, m >= 1, l + r + m <= 10;   (N2) Z(b, l+m), Z(a, r+m);   (N3) (b, l+m) and (a, r+m) are not (1,1).
(3) j in B, adjacent to i. Let a = d_A(j), b = d_B(i), l = d_C(i), r = d_C(j); no event is adjacent to both:
  (E1) l, r >= 1, l + r <= 10;   (E2) Z(b,l), Z(a,r);   (E3) not a = b = 1, and (b,l), (a,r) are not (1,1);   (E4) if a = 1 or b = 1, then l + r = 10.
There are 8,657 names with these properties (4,897 + 2,896 + 864). Up to the exchange of i and j and, in (1), of B and C these are 3,234 types (1,287 + 1,502 + 445).
Those without a leaf among i, j are 1,646 types (782 + 652 + 212). These are exactly the two lists used by the certificates.

Proof. (1) (S1) is Lemma 1(a) and (c) with s = 2. (S2) Let b in B be adjacent to i and not to j. By maximality b and j have a common neighbour c in C. c is not adjacent to i
(triangle i, b, c), so c counts in r_C. Conversely let c in C be adjacent to j and not to i. By maximality c and i have a common neighbour b in B, which is not adjacent to j
(triangle j, b, c), so b counts in l_B. Exchange B and C for the second statement. (S3) On a path i - b - c - j with b in B, c in C the event b is not adjacent to j and c
is not adjacent to i (triangles), so l_B, r_C > 0; a path i - c - b - j gives l_C, r_B > 0. One of the two exists by Lemma 1(b). (S4) There is no edge between N_B(i) and
N_C(i), nor between N_B(j) and N_C(j). An event of B adjacent to i and j has no neighbour in N_C(i) or N_C(j), and the same with B and C exchanged. (S5) Lemma 1(e). (S6)
Lemma 1(g).
(2) i is not in N_A(j) and j not in N_B(i), so a, b <= 9. m >= 1 is maximality. (N2) as (S4), (N3) is Lemma 1(g).
(3) N_C(i) and N_C(j) are disjoint (triangle). (E2) as (S4). (E3) Lemma 1(f), (g). (E4) If b = 1, then j is the only neighbour of i in B, so l = 10 - r by Lemma 1(h); the
same for a = 1. The numbers are a finite count (enumerate_types.py). QED

**One variable for all names of a type.** The sums that define r(q) and g_q run over all six orders and all ordered pairs. Exchanging i and j (with A and B if j is in B)
or, for j in A, exchanging the names B and C permutes the summands. So r(q') = r(q) and g_q'(u',v') = g_q(u,v) for the renamed data. The model has one set of variables for
every orbit of names under these exchanges (4 or 2 maps), and every orbit has exactly one set. A type that is mapped to itself by an exchange has the corresponding
variables equal, which are extra (true) equations.

**The two cases.** Fix one completion G of the support. Either G has no leaf, or it has at least one. In the first case no pair (i,j) has a leaf among its two events, so
only names without the degree 1 among d_B(i), d_C(i), d_A(j) or d_B(j), d_C(j) have positive frequency: the 1,646 types. In the second case row 110 (section 3.6) holds, and
all 3,234 types are admitted. "Leaf" has the same meaning in both cases and in the list, a degree 1 in G, not in the support.

## 3. The rows of elem.py

For a function h of the name, sum over the names q with first event in class d of h(q) r(q) = E[1_d (1/9) sum over j in A, j not i, of h(name(i,j))] for names with j in A, and
E[1_d (1/10) sum over j in B of h(name(i,j))] for names with j in B. With g_q(f_i,f_i) in place of r(q) the weight 10 p_i appears under E, with g_q(f_j,f_j) the weight 10 p_j.
The degrees of i and j are functions of the name. This translates each row into the statement given here.

### 3.1 E elem.py:counts:99
Statement. For every class d and w = 1 or 10 p_i:
   E[ 1_d w ( sum over j in A of d_B(j)  -  sum over y in B of d_A(y) ) ] = 0.
Proof. Both sums are the number of edges between A and B. In the row the term j = i is written as d_B(i) = first entry of d; the other nine terms come from the names with
j in A (factor 9), the second sum from the names with j in B (factor 10). QED   Facts used: none.

### 3.2 E elem.py:counts:100
Statement. For every class d = (d1,d2) with d1 < d2 and both weights:
   E[ 1_d w ( sum over y in B of d_C(y)  -  sum over z in C of d_B(z) ) ] = 0.      (row = 1/10 of this)
Proof. Both sums are the number of edges between B and C. The second sum is read from the table of names with j in B after exchanging the names B and C: the first event then has the
class (d2,d1). For d1 = d2 the statement is empty because of the symmetry of E. QED   Facts used: none.

### 3.3 I elem.py:build:93
Statement. For i in A let S_i be the set of the j in A, j not i, without a common neighbour with i in B or C. For every class d
   10 E[ 1_d ( 1 - 9 p_i - p(S_i) ) ] >= 0.
Proof. An event of S_i has distance at least three from i in the support, so p(S_i) <= 1 - 9 p_i by fact 3. (Direct proof: let v = f_S, S = S_i, m = p(S), F = P_A+P_B+P_C and
E = F - 3/2 - (3/2) psi psi*. <g_i|P_X|v> = 0 for every context X, hence 0 = <g_i|F v> = <E g_i|v> + (3/2) s_i m. As E psi = 0, |E g_i|^2 = (1 - 9 p_i)/4 and
|v - m psi|^2 = m(1-m), Cauchy-Schwarz gives 9 p_i m <= (1 - 9 p_i)(1 - m), which is m <= 1 - 9 p_i.) In the row the names with m_B = m_C = 0 are the pairs with j in S_i, and
9/540 = 1/60. QED   Facts used: 3 (second half).

### 3.4 I elem.py:counts:102
Statement. For every class d without the entry 1 and both weights:  E[ 1_d w ( 1 - number of leaves in A other than i ) ] >= 0.
Proof. Lemma 1(e): A has at most one leaf; w >= 0. QED   Facts used: 4.

### 3.5 I elem.py:counts:103
Statement. For every class d and both weights:  E[ 1_d w ( 1 - number of leaves in B ) ] >= 0  and  E[ 1_d w ( 1 - number of leaves in C ) ] >= 0.
Proof. As 3.4. The second row is read from the names whose first event has the reversed class (exchange of B and C). j is a leaf if and only if 1 is one of its two degrees,
which are part of the name. QED   Facts used: 4.

### 3.6 I elem.py:problem:110
Statement. (number of leaves among the thirty events) - 1 >= 0.
Proof. The assumption of case (b). The sum of r(q) over all names with j in A whose first event is a leaf is E[1 if i is a leaf] = (number of leaves)/30, because every event is
the first event of 1/30 of the total weight. The row is 30 times this minus 1. QED   Facts used: none.

### 3.7 I elem.py:profile:75
Statement. Let q be a type with j in A for which one of l_B, r_B, l_C, r_C is zero. The sum over the pairs of type q of weight * ( 16 - 90 (p_i + p_j) ) is >= 0.
Proof. Say l_B = 0 or r_C = 0, that is, N_B(i) is contained in N_B(j) or N_C(j) in N_C(i). Then G has no path i - b - c - j with b in B, c in C: b would be adjacent to j, or c to i,
which gives a triangle. By fact 3, p_i + p_j < 8/45 = 16/90. If r_B = 0 or l_C = 0 the same holds for paths i - c - b - j. QED   Facts used: 3 (first half).

### 3.8 I elem.py:profile:81
Statement. Let q be a type with j in A, let (X,Y) = (B,C) or (C,B), M = set of the m = m_X >= 1 common neighbours of i and j in X, u = 10 - u_Y = number of events of Y that are
adjacent to neither i nor j. For u >= 2 let need = max(0, m - number of subsets with at least three elements of a u-set). The sum over the pairs of type q of
   weight * 10 * ( 15 * sum over z in M of (1 - 9 p_z)  -  need )       is >= 0 (rows for 2 <= u <= 7, need > 0), and for u = 1 the sum of
   weight * 10 * ( 25 * sum over z in M of (1 - 9 p_z)  -  16 )         is >= 0.
Proof. For z in M the set N_Y(z) contains no event of N_Y(i) or N_Y(j) (triangle), so it is a nonempty subset of a fixed u-set. These subsets are different for different z (Lemma 1(b)).
So at least need of the z in M have d_Y(z) <= 2. For such z let x = p(N_Y(z)) <= 2/9. By fact 5, 1/p_z >= 1/x + 1/y + 1/(1-x-y) >= 1/x + 4/(1-x), so
p_z <= h(x) = x(1-x)/(1+3x). h is increasing on [0,1/3], since h'(x) = (1+x)(1-3x)/(1+3x)^2, so p_z <= h(2/9) = 14/135 and 1 - 9 p_z >= 1/15. All other z contribute
1 - 9 p_z >= 0. If u = 1, every z in M has exactly one neighbour in Y, so it is a leaf and 1 - 9 p_z >= 16/25; M is not empty. QED   Facts used: 1, 2, 4, 5.

### 3.9 I elem.py:profile:84
Statement. Let q be a type of adjacent pairs in which y is the only neighbour of x in the context of y ((x,y) = (i,j) or (j,i)). The sums over the pairs of type q of
   weight * 10 ( 1 - 4 p_x - 9 p_y )    and    weight * 2 ( 64 - 625 p_x - 495 p_y )      are >= 0.
Proof. Lemma 1(e). QED   Facts used: 4.

### 3.10 I elem.py:profile:87
Statement. For every type q and each of its two events s, with degrees a <= b towards the two other contexts, the sum over the pairs of type q of weight * ( num - den * 10 p_s ) is >= 0,
where num/den = K(a,b) is the following bound for 10 p_s:
   K(1,b) = 2/5 for 2 <= b <= 8,  K(1,9) = 80/297,
   K(2,b) = 25/27, 40/39, 28/27, 40/39, 25/27, 20/27, 14/27 for b = 2, ..., 8,
   K(3,5) = 200/189, K(3,6) = 25/27, K(3,7) = 2/3, K(4,5) = 40/39, K(4,6) = 50/69, K(5,5) = 20/27        (no row for (3,3), (3,4), (4,4)).
Proof. For a = 1, b <= 8 this is p_s <= 1/25 (Lemma 1(e)). Otherwise let x, y be the total probabilities of the a and b neighbours and z = 1 - x - y. Then (a-1)/9 <= x <= a/9, since the other
10 - a events of that context have probability at most 1/9 each (fact 1), and (b-1)/9 <= y <= b/9. The vectors P_N psi, P_N' psi (N, N' the two neighbourhoods) and
psi - P_N psi - P_N' psi are orthogonal (I3) with squared norms x, y, z and overlaps s, s, -s with g_s (s = s_s the overlap with psi), because N and N' contain all events with nonzero
overlap. Bessel gives 1 >= p_s (1/x + 1/y + 1/z), which is fact 5 for the degrees of the completed graph. For any reals with t1 + t2 + t3 = 1, Cauchy-Schwarz gives
   1/(1/x + 1/y + 1/z) <= x t1^2 + y t2^2 + z t3^2.
With t1 : t2 : t3 = 1/x0 : 1/y0 : 1/z0 for the point (x0,y0,z0) of the table, the right side is a linear function of (x,y) whose maximum over the rectangle is its value K/10 at (x0,y0).
   (1,9): (1/18, 8/9, 1/18)    (2,2): (2/9, 2/9, 5/9)     (2,3): (2/9, 1/3, 4/9)     (2,4): (2/9, 7/18, 7/18)   (2,5): (2/9, 4/9, 1/3)    (2,6): (2/9, 5/9, 2/9)
   (2,7): (1/6, 2/3, 1/6)      (2,8): (1/9, 7/9, 1/9)     (3,5): (5/18, 4/9, 5/18)   (3,6): (2/9, 5/9, 2/9)     (3,7): (2/9, 2/3, 1/9)    (4,5): (1/3, 4/9, 2/9)
   (4,6): (1/3, 5/9, 1/9)      (5,5): (4/9, 4/9, 1/9)
(caps.py checks the 14 cases exactly; K is the true maximum in each case.) QED   Facts used: 1, 4, 5.

## 4. The rows of marginals.py: capacities

Statement (G capacity:83 and I capacity:82). Fix a class d, t = 0 or 1 and an integer beta. Consider the triples (i,z,j) with i in A of class d, z in N_B(i), and j a neighbour of z in A
different from i (t = 0) or in C (t = 1). Put
   D(z) = d_C(z),  cap(i,j) = 10 - |N_C(i) or N_C(j)|  (union)      for t = 0,
   D(z) = d_A(z),  cap(i,j) = 10 - d_A(j)                            for t = 1,
and let T be the set of the triples with D(z) <= beta < cap(i,j). With S[h] = (1/60) sum over the orders and the triples in T of h, put
   R = S[1],  T1 = S[10 p_i],  W = S[10 p_z],  X = S[10 [f_i,f_z]],  H = S[10 |<g_z|f_i>|^2].
Then R >= 0, 10 R - 9 T1 >= 0, 10 R - 9 W >= 0, T1 - H >= 0 (the four rows of line 82, in this order), and the matrix ((W,X),(X,H)) is positive semidefinite (line 83).
Proof. The four inequalities hold for every single triple, by p <= 1/9 (fact 1) and |<g_z|f_i>| <= |f_i|. The matrix ((p_z, [f_i,f_z]), ([f_i,f_z], |<g_z|f_i>|^2)) is the
real part of the Gram matrix of f_z and P_z f_i = g_z <g_z|f_i>, since <f_z|P_z f_i> = <f_z|f_i>. It remains to express the sums over T by variables. For every triple D(z) <= cap(i,j):
z is adjacent to i and j (t = 0), so N_C(z) avoids N_C(i) and N_C(j); for t = 1, z in B and j in C are adjacent, so N_A(z) avoids N_A(j). Hence T is the set of the triples with
D(z) <= beta minus its subset cap(i,j) <= beta. The sums over the first set are read from the adjacent pairs (i,z): D(z) is a degree of z, and z has d_A(z) - 1 (t = 0) or d_C(z) (t = 1)
partners j; |<g_z|f_i>|^2 = p_i |<g_i|g_z>|^2 is the energy variable of the pair. The sums over the second set are read from the pairs (i,j): cap(i,j) is a function of the name, and the
sum over the common neighbours z in B of 1, p_i, p_z, [f_i,f_z], |<g_z|f_i>|^2 is m, m p_i, |f_M|^2, [f_i,f_M], |P_M f_i|^2 for the class M of common neighbours in B. For t = 1 the pair
(i,j) lies in the contexts A, C; it is read from the names with the roles of B and C exchanged, where i has the reversed class and M lies in the third context. The factors 10, 9 + t turn
the weights 1/600, 1/540, 1/600 into 1/60. QED   Facts used: 1.
(In the code beta runs through the values of cap that occur and are smaller than the largest D that occurs. The statement holds for every beta.)

## 5. The rows of fan.py

Statement (E fan.py:apply:127). Let d be a class, and for i in A let B_i = f_{N_B(i)}, C_i = f_{N_C(i)}, Q_i = P_C f_i. Then, always with the factor 1_d under E,
 (1) E[ sum over j in A, j not i, of [Z, f_{N_B(j)}]  -  sum over y in B of d_A(y) [Z, f_y] ] = 0       for Z = C_i, Q_i;
 (2) E[ sum over y in B of [Z, f_{N_A(y)}]  -  sum over j in A of d_B(j) [Z, f_j] ] = 0                 for Z = B_i, C_i, Q_i;
 (3) E[ sum over y in B of [B_i, f_{N_C(y)}]  -  sum over z in C of d_B(z) [B_i, f_z] ] = 0;
 (4) E[ sum over y in B of [B_i, P_C f_y]  -  [B_i, psi] ] = 0.
(The stored rows are 10 times (1), (2), (4) and 1 times (3).)
Proof. For any vector Z and contexts X, Y: the sum over x in X of [Z, f_{N_Y(x)}] is the sum over the edges xy between X and Y of [Z, f_y], that is, the sum over y in Y of
d_X(y) [Z, f_y]. In (1) the missing term j = i is [Z, f_{N_B(i)}] = 0 for Z in the span of N_C(i) by (I3); Q_i lies in this span by (I2). In (2) the term j = i is d_B(i) [Z, f_i]; it is
contained in the row with the constant first entry of d. In (3) the second sum is read from the names with B and C exchanged (reversed class). (4) is (I4): the f_y add up to psi and
P_C psi = psi. All products are entries of the pair (i,y) or (i,j): the neighbourhoods are unions of classes and Q_i is the sum of the P_S f_i over the classes S in N_C(i). In (4) the
context C contains neither i nor y, so P_C f_y is available too. QED   Facts used: none (triangle-freeness and the state sums).

