## 4. The rows of elem.py

For a function h of the name, sum over the names q with first event in class d of h(q) r(q) = E[1_d (1/9) sum over j in A, j not i, of h(name(i,j))] for names with j in A, and
E[1_d (1/10) sum over j in B of h(name(i,j))] for names with j in B. With g_q(f_i,f_i) in place of r(q) the weight 10 p_i appears under E, with g_q(f_j,f_j) the weight 10 p_j.
The degrees of i and j are functions of the name. This translates each row into the statement given here.

### 4.1 E elem.py:counts:99
Statement. For every class d and w = 1 or 10 p_i:
   E[ 1_d w ( sum over j in A of d_B(j)  -  sum over y in B of d_A(y) ) ] = 0.
Proof. Both sums are the number of edges between A and B. In the row the term j = i is written as d_B(i) = first entry of d; the other nine terms come from the names with
j in A (factor 9), the second sum from the names with j in B (factor 10). QED   Facts used: none.

### 4.2 E elem.py:counts:100
Statement. For every class d = (d1,d2) with d1 < d2 and both weights:
   E[ 1_d w ( sum over y in B of d_C(y)  -  sum over z in C of d_B(z) ) ] = 0.      (row = 1/10 of this)
Proof. Both sums are the number of edges between B and C. The second sum is read from the table of names with j in B after exchanging the names B and C: the first event then has the
class (d2,d1). For d1 = d2 the statement is empty because of the symmetry of E. QED   Facts used: none.

### 4.3 I elem.py:build:93
Statement. For i in A let S_i be the set of the j in A, j not i, without a common neighbour with i in B or C. For every class d
   10 E[ 1_d ( 1 - 9 p_i - p(S_i) ) ] >= 0.
Proof. The events of S_i have no common neighbour with i in G, so none in the support, and Lemma 0(e) gives p(S_i) <= 1 - 9 p_i. In the row the names with m_B = m_C = 0 are the pairs
with j in S_i. QED   Facts used: 3 (second half).

### 4.4 I elem.py:counts:102
Statement. For every class d without the entry 1 and both weights:  E[ 1_d w ( 1 - number of leaves in A other than i ) ] >= 0.
Proof. Lemma 1(e): A has at most one leaf; w >= 0. QED   Facts used: 4.

### 4.5 I elem.py:counts:103
Statement. For every class d and both weights:  E[ 1_d w ( 1 - number of leaves in B ) ] >= 0  and  E[ 1_d w ( 1 - number of leaves in C ) ] >= 0.
Proof. As 4.4. The second row is read from the names whose first event has the reversed class (exchange of B and C). j is a leaf if and only if 1 is one of its two degrees,
which are part of the name. QED   Facts used: 4.

### 4.6 I elem.py:problem:110
Statement. (number of leaves among the thirty events) - 1 >= 0.
Proof. The assumption of case (b). The sum of r(q) over all names with j in A whose first event is a leaf is E[1 if i is a leaf] = (number of leaves)/30, because every event is
the first event of 1/30 of the total weight (two orders, nine partners, weight 1/540). The row is 30 times this minus 1. QED   Facts used: none.

### 4.7 I elem.py:profile:75
Statement. Let q be a type with j in A for which one of l_B, r_B, l_C, r_C is zero. The sum over the pairs of type q of weight * ( 16 - 90 (p_i + p_j) ) is >= 0.
Proof. Say l_B = 0 or r_C = 0, that is, N_B(i) is contained in N_B(j) or N_C(j) in N_C(i). Then G has no path i - b - c - j with b in B, c in C: b would be adjacent to j, or c to i,
which gives a triangle. So the support has no such path, and Lemma 0(d) gives p_i + p_j < 8/45 = 16/90. If r_B = 0 or l_C = 0, exchange B and C. QED   Facts used: 3 (first half).

### 4.8 I elem.py:profile:81
Statement. Let q be a type with j in A, let (X,Y) = (B,C) or (C,B), M = set of the m = m_X >= 1 common neighbours of i and j in X, u = 10 - u_Y = number of events of Y that are
adjacent to neither i nor j. For u >= 2 let need = max(0, m - number of subsets with at least three elements of a u-set). The sum over the pairs of type q of
   weight * 10 * ( 15 * sum over z in M of (1 - 9 p_z)  -  need )       is >= 0 (there is a row if need > 0, which happens for u = 2, 3, 4), and for u = 1 the sum of
   weight * 10 * ( 25 * sum over z in M of (1 - 9 p_z)  -  16 )         is >= 0.   (u = 0 does not occur: Z(m_X, u_Y) with u_Y = 10.)
Proof. For z in M the set N_Y(z) contains no event of N_Y(i) or N_Y(j) (triangle), so it is a nonempty subset of a fixed u-set. These subsets are different for different z (Lemma 1(b)).
So at least need of the z in M have d_Y(z) <= 2. For such z let x = p(N_Y(z)) <= 2/9 and y = p(N(z)) for the other context. By (B) in 4.10, 1/p_z >= 1/x + 1/y + 1/(1-x-y) >= 1/x + 4/(1-x), so
p_z <= h(x) = x(1-x)/(1+3x). h is increasing on [0,1/3], since h'(x) = (1+x)(1-3x)/(1+3x)^2, so p_z <= h(2/9) = 14/135 and 1 - 9 p_z >= 1/15. All other z contribute
1 - 9 p_z >= 0. If u = 1, every z in M has exactly one neighbour in Y, so it is a leaf and 1 - 9 p_z >= 16/25 (Lemma 1(e)); M is not empty. In the row the sum of the 10 p_z over M is the
entry g_q(f_M,f_M). QED   Facts used: 1, 2, 4, 5.

### 4.9 I elem.py:profile:84
Statement. Let q be a type of adjacent pairs in which y is the only neighbour of x in the context of y ((x,y) = (i,j) or (j,i)). The sums over the pairs of type q of
   weight * 10 ( 1 - 4 p_x - 9 p_y )    and    weight * 2 ( 64 - 625 p_x - 495 p_y )      are >= 0.
Proof. Lemma 1(e). QED   Facts used: 4.

### 4.10 I elem.py:profile:87
Statement. For every type q and each of its two events s, with degrees a <= b towards the two other contexts, the sum over the pairs of type q of weight * ( num - den * 10 p_s ) is >= 0,
where num/den = K(a,b) is the following bound for 10 p_s:
   K(1,b) = 2/5 for 2 <= b <= 8,  K(1,9) = 80/297,
   K(2,b) = 25/27, 40/39, 28/27, 40/39, 25/27, 20/27, 14/27 for b = 2, ..., 8,
   K(3,5) = 200/189, K(3,6) = 25/27, K(3,7) = 2/3, K(4,5) = 40/39, K(4,6) = 50/69, K(5,5) = 20/27        (no row for (3,3), (3,4), (4,4)).
Proof. For a = 1, b <= 8 this is p_s <= 1/25 (Lemma 1(e)). Otherwise let x, y be the total probabilities of the a and b neighbours and z = 1 - x - y. Then (a-1)/9 <= x <= a/9, since the other
10 - a events of that context have probability at most 1/9 each (fact 1), and (b-1)/9 <= y <= b/9. The vectors P_N psi, P_N' psi (N, N' the two neighbourhoods) and
psi - P_N psi - P_N' psi are orthogonal (I3), their squared norms are x, y, z, and their overlaps with g_s are s_s, s_s, -s_s, because N and N' contain all events of their contexts that are not
orthogonal to g_s. In particular z > 0, and Bessel's inequality for g_s gives
   (B)   1 >= p_s (1/x + 1/y + 1/z),
which is fact 5 for the degrees of G. For any reals with t1 + t2 + t3 = 1, Cauchy-Schwarz gives
   1/(1/x + 1/y + 1/z) <= x t1^2 + y t2^2 + z t3^2.
With t1 : t2 : t3 = 1/x0 : 1/y0 : 1/z0 for the point (x0,y0,z0) of the table, the right side is a linear function of (x,y) whose maximum over the rectangle is its value K/10 at (x0,y0).
   (1,9): (1/18, 8/9, 1/18)    (2,2): (2/9, 2/9, 5/9)     (2,3): (2/9, 1/3, 4/9)     (2,4): (2/9, 7/18, 7/18)   (2,5): (2/9, 4/9, 1/3)    (2,6): (2/9, 5/9, 2/9)
   (2,7): (1/6, 2/3, 1/6)      (2,8): (1/9, 7/9, 1/9)     (3,5): (5/18, 4/9, 5/18)   (3,6): (2/9, 5/9, 2/9)     (3,7): (2/9, 2/3, 1/9)    (4,5): (1/3, 4/9, 2/9)
   (4,6): (1/3, 5/9, 1/9)      (5,5): (4/9, 4/9, 1/9)
(caps.py checks the 14 cases exactly; K is the true maximum in each case.) QED   Facts used: 1, 4, 5.

## 5. The rows of marginals.py: capacities

Statement (G capacity:83 and I capacity:82). Fix a class d, t = 0 or 1 and an integer beta. Consider the triples (i,z,j) with i in A of class d, z in N_B(i), and j a neighbour of z in A
different from i (t = 0) or in C (t = 1). Put
   D(z) = d_C(z),  cap(i,j) = 10 - |N_C(i) u N_C(j)|  (union)       for t = 0,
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

## 6. The rows of fan.py

Statement (E fan.py:apply:127). Let d be a class, and for i in A let B_i = f_{N_B(i)}, C_i = f_{N_C(i)}, Q_i = P_C f_i. Then, always with the factor 1_d under E,
 (1) E[ sum over j in A, j not i, of [Z, f_{N_B(j)}]  -  sum over y in B of d_A(y) [Z, f_y] ] = 0       for Z = C_i, Q_i;
 (2) E[ sum over y in B of [Z, f_{N_A(y)}]  -  sum over j in A of d_B(j) [Z, f_j] ] = 0                 for Z = B_i, C_i, Q_i;
 (3) E[ sum over y in B of [B_i, f_{N_C(y)}]  -  sum over z in C of d_B(z) [B_i, f_z] ] = 0;
 (4) E[ sum over y in B of [B_i, P_C f_y]  -  [B_i, psi] ] = 0.
(The stored rows are 10 times (1), (2), (4) and 1 times (3).)
Proof. For any vector Z and contexts X, Y: the sum over x in X of [Z, f_{N_Y(x)}] is the sum over the edges xy between X and Y of [Z, f_y], that is, the sum over y in Y of
d_X(y) [Z, f_y]. In (1) the missing term j = i is [Z, f_{N_B(i)}] = 0 for Z in the span of N_C(i) by (I3); Q_i lies in this span by (I2). In (2) the term j = i is d_B(i) [Z, f_i]; it is
contained in the row with the constant first entry of d. In (3) the second sum is read from the names with B and C exchanged (reversed class). (4) holds because the f_y add up to psi and
P_C psi = psi. All products are entries of the pair (i,y) or (i,j): the neighbourhoods are unions of classes and Q_i is the sum of the P_S f_i over the classes S in N_C(i). In (4) the
context C contains neither i nor y, so P_C f_y is available too. QED   Facts used: none (triangle-freeness and the state sums).

