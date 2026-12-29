# Review, part "types": the list of pair types and the rows that count

Result: all thirteen code lines are valid, and the list of pair types is complete: every pair of events of a genuine realization has a type in the list
(Theorem 2). The only input that is not proved in this text is the strict form of fact 6 (2 <= s <= 8, notes 32, 33, 35). No error was found.
Section 7 says how everything was confirmed, section 8 contains remarks that do not matter for the proof.

## 0. Notation

Setting: psi is a unit vector; A, B, C are orthonormal sets of ten events g_i; psi lies in the span of each; the phases are chosen such that
s_i = <psi|g_i> > 0; p_i = s_i^2; f_i = s_i g_i. Two events of different contexts are adjacent in the support graph if they are not orthogonal; the support graph has no
triangle. G is a maximal triangle-free graph on the thirty events that contains the support graph and has edges only between different contexts. One such G is fixed for
the realization. From section 2 on, "adjacent", "neighbour", "degree" refer to G; nonadjacent events of different contexts are orthogonal.

- [u,v] = Re <u|v>. For a set S of events of one context f_S = sum of f_s and p(S) = sum of p_s over s in S; P_S = projection onto the span of the g_s, s in S.
  P_X = projection onto the span of the context X; F = P_A + P_B + P_C.
- N_X(i) = set of neighbours of i in the context X, d_X(i) = |N_X(i)|.
- "Order" = one of the six orders (A,B,C) of the three contexts. The class of i in A is the ordered pair (d_B(i), d_C(i)).
- E[h] = (1/60) sum of h over the six orders and the ten i in A. 1_d = 1 if the class of i is d, else 0. w stands for one of the weights 1 and 10 p_i.
- An ordered pair (i,j) with i, j in A, i not j, has weight 1/540, an ordered pair with i in A, j in B has weight 1/600 (so that the 540 or 600 pairs in all six
  orders have total weight 1). Hence 9/540 = 10/600 = 1/60: a sum over j in A with factor 9, or over j in B with factor 10, turns into E[ sum over j ].
- Leaf: an event with exactly one neighbour in at least one of the two other contexts.

Type (name) of an ordered pair (i,j), i in A, j in A or B: the information "same context / different contexts, adjacent or not" and for every context X the three numbers
   l_X = |N_X(i) minus N_X(j)|,  r_X = |N_X(j) minus N_X(i)|,  m_X = |N_X(i) n N_X(j)|       (i and j themselves are not counted).
For a name q the model has the frequency r(q) = total weight of the ordered pairs (in all six orders) with name q, and the entries
   g_q(u,v) = sum over these pairs of weight * 10 [u,v]
for the vectors psi, f_i, f_j, f_S (S one of the classes "adjacent to i only, to j only, to both" of one context) and P_S f_i, P_S f_j (S a class in a context
without i and j).

Identities used everywhere:
 (I1) [f_S,psi] = |f_S|^2 = p(S); different events of one context are orthogonal; the f_y of a context add up to psi; P_X psi = psi.
 (I2) P_X f_i = P_S f_i for S = N_X(i), X not the context of i, because the other events of X are orthogonal to f_i.
 (I3) If there is no edge between S in X and T in Y, X not Y, then span(S) and span(T) are orthogonal. By triangle-freeness this applies to S = N_B(i), T = N_C(i).

## 1. The input facts

The next lemma contains facts 1 to 4 of conditions.txt and the weak form of fact 6; fact 5 is proved in section 4.10.

**Lemma 0.** Neighbourhoods are those of the support graph here. Let E = F - 3/2 - (3/2) psi psi*.
 (a) E psi = 0 and |E g_x|^2 = (1 - 9 p_x)/4 for every event x. So p_x <= 1/9, and the ten numbers 1 - 9 p_x of a context add up to 1.
 (b) If two events a, a' of X have p_a = p_a' = 1/9 and Y is another context, then p(N_Y(a)) = 1/3 and p(N_Y(a) n N_Y(a')) = 1/12.
 (c) Any two events i, j of a context are joined by a path i - y - z - j with y and z in the two other contexts (y in one of them, z in the other).
 (d) If i, j in A are not joined by a path i - b - c - j with b in B, c in C, then p_i + p_j < 8/45.
 (e) If S is a set of events of A other than i that have no common neighbour with i, then p(S) <= 1 - 9 p_i.
 (f) If x has exactly one neighbour y in some other context, then p_x (1 - 5 p_y) <= p_y (1 - 9 p_y).
 (g) Every s events of a context have at least s neighbours in every other context.

Proof. (a) F psi = 3 psi gives E psi = 0. Let x be in X, and let u, v be the projections of g_x onto the spans of the two other contexts. By triangle-freeness u is orthogonal to v. So
F g_x = g_x + u + v, <g_x|F g_x> = 1 + |u|^2 + |v|^2, |F g_x|^2 = 1 + 3|u|^2 + 3|v|^2, and |(F - 3/2) g_x|^2 = |F g_x|^2 - 3 <g_x|F g_x> + 9/4 = 1/4. As (F - 3/2) psi = (3/2) psi,
|E g_x|^2 = 1/4 - 2 (9/4) p_x + (9/4) p_x = (1 - 9 p_x)/4.
(b) E g_a = 0 says F g_a = (3/2) g_a + psi/2. So T = F - P_X satisfies T g_a = g_a/2 + psi/2, and T psi = 2 psi, hence T w = w/2 for w = g_a - psi/3. If T w = w/2 and Y, Z are the other
contexts, then |P_Z w|^2 = |w/2 - P_Y w|^2 = |w|^2/4, and the same with Y and Z exchanged; by polarization <w|P_Y w'> = <w|w'>/4 for any two such vectors. The vectors w = g_a - psi/3,
w' = g_a' - psi/3 are orthogonal to psi, |w|^2 = 8/9 and <w|w'> = -1/9. So <g_a|P_Y g_a> = 1/9 + 2/9 = 1/3 and <g_a|P_Y g_a'> = 1/9 - 1/36 = 1/12. If y in Y is a neighbour of a, then
<g_y|P_Z g_a> = 0 (triangle), so 2 <g_y|g_a> = <g_y|F g_a> = (3/2) <g_y|g_a> + s_y/2, that is <g_y|g_a> = s_y. Insert this into <g_a|P_Y g_a'> = sum over y of <g_a|g_y><g_y|g_a'>.
(c) Suppose there is no such path. Replace the events i, j of A by the single vector g' = (f_i + f_j)/|f_i + f_j|. The nine vectors are orthonormal and psi is still the sum of the f of the new
context. If g' is not orthogonal to b, then b is adjacent to i or to j. So a triangle g', b, c would give a triangle i, b, c or j, b, c or a path i - b - c - j or i - c - b - j. Hence the new
system has no triangle, and (a), (b) hold for it. By (a) its nine events a have p_a = 1/9. By (b) any two of them have a common neighbour in B, and by its proof
s_b = sum over a of <g_b|g_a><g_a|psi> = (s_b/3) * (number of neighbours of b among the nine), so every b in B has exactly three neighbours among them. Each b serves 3 of the 36 pairs, so B has
at least 12 events, a contradiction.
(d) Let H be the real part of the Gram matrix of psi, f_i, f_j, P_B f_i, P_C f_i, P_B f_j, P_C f_j (numbered 0 to 6). Then H_00 = 1; H_01 = H_11 = H_03 = H_04 = p_i; H_02 = H_22 = H_05 = H_06 = p_j;
H_12 = 0; H_13 = H_33, H_14 = H_44, H_25 = H_55, H_26 = H_66; H_15 = H_23 = H_35; H_16 = H_24 = H_46; H_34 = H_56 = 0, because <P_B f_i|P_C f_i> is a sum over triangles; and H_36 = 0, because
<P_B f_i|P_C f_j> is a sum over the paths i - b - c - j. Let Q be 1/90000 times the symmetric matrix
      16000    32211    32211   -69993   -52353   -52353   -69993
      32211    90270    39546  -171360  -171369   -39546  -110646
      32211    39546    90270  -110646   -39546  -171369  -171360
     -69993  -171360  -110646   342720   308061   150192   270000
     -52353  -171369   -39546   308061   342738        0   150192
     -52353   -39546  -171369   150192        0   342738   308061
     -69993  -110646  -171360   270000   150192   308061   342720
Adding up the coefficients of the free numbers gives tr(QH) = 8/45 - p_i - p_j (for example the coefficient of p_i is 2*32211 + 90270 - 2*69993 - 2*52353 = -90000). Q is positive definite: its
leading principal minors are positive (exact, fact3.py, print_q.py). As H is positive semidefinite and not zero, tr(QH) > 0.
(e) Let v = f_S and m = p(S) = |v|^2 = <psi|v>. <g_i|P_X v> = 0 for every context X, so <g_i|F v> = 0 and <E g_i|v> = -(3/2) s_i m. As E psi = 0, v may be replaced by v - m psi, whose squared
norm is m(1 - m). By Cauchy-Schwarz and (a), 9 p_i m^2 <= (1 - 9 p_i) m (1 - m). For m > 0 this is m <= 1 - 9 p_i.
(f) Let x be in X, y in Y. s_x = sum over Y = s_y <g_y|g_x>, so <g_x|g_y> = s_x/s_y. x and y have no common neighbour, so <g_x|F g_y> = 2 s_x/s_y and <g_x|E g_y> = (s_x/(2 s_y)) (1 - 3 p_y). As
E psi = 0, this is also <g_x - s_x psi|E g_y>. By Cauchy-Schwarz and (a), p_x (1 - 3 p_y)^2 <= p_y (1 - p_x)(1 - 9 p_y), and (1 - 3 p_y)^2 + p_y (1 - 9 p_y) = 1 - 5 p_y.
(g) Let S in A have s events and only k < s neighbours in B, and let T be the other 10 - k events of B. f_S and f_T are orthogonal, so p(S) + p(T) <= 1 (Bessel for psi). By (a)
p(S) >= 1 - (10 - s)/9 and p(T) >= 1 - k/9 >= 1 - (s-1)/9; the sum of these bounds is 1. So the 10 - s events of A outside S and the k = s - 1 neighbours have p = 1/9. One of the numbers 10 - s and
s - 1 is at least 2, so some context X has two events a, a' with p = 1/9. Let Y be another context. By (b) the common neighbours of a and a' in Y have total probability 1/12, the remaining
neighbours of a and those of a' have 1/4 each, and the other events of Y have 1 - 1/12 - 1/2 = 5/12. As p <= 1/9 these are at least 1, 3, 3 and 4 events, so |Y| >= 11, a contradiction. QED

## 2. Properties of the completed graph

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
(b) The path exists in the support (Lemma 0(c)), hence in G. Suppose N_Y(i) = N_Y(j) and let i - u - v - j be such a path. If u is in Y, then u is adjacent to j as well and
u, v, j is a triangle; if v is in Y, then v is adjacent to i and i, u, v is a triangle.
(c) This is fact 6 (for s = 1, 9, 10 Lemma 0(g)); it holds in the support, and neighbourhoods only grow when edges are added.
(d) The events of S have all their Y-neighbours outside T, so by (c) 10 - |T| >= |S|, with > if 2 <= |S| <= 8; the same with S and T exchanged. |S| = 10 would give T
empty. So |S| + |T| <= 9 if one of the two sizes lies between 2 and 8. Otherwise both are 1 or 9, and 9 + 9 violates |S| + |T| <= 10.
(e) By (a) the only neighbour in G is also the only neighbour in the support, so Lemma 0(f) applies: p_x <= phi(p_y) with phi(t) = t(1-9t)/(1-5t). phi(t) < t for t > 0.
phi'(t) = (1-3t)(1-15t)/(1-5t)^2, so phi <= phi(1/15) = 1/25 on [0,1/9]. A leaf has 1 - 9 p_x >= 16/25, and these numbers are nonnegative and add up to 1 over a context (Lemma 0(a)), so there is at
most one leaf. phi(t) = 9t/5 + 4/25 - (4/25)/(1-5t) is concave for t < 1/5, so it lies below its tangents. At t = 1/9: value 0, slope -9/4, so p_x <= (1 - 9 p_y)/4.
At t = 4/45: value 4/125, slope -99/125, so p_x <= 4/125 + (99/125)(4/45) - (99/125) p_y = 64/625 - (99/125) p_y.
(f) By (e) p_x < p_y < p_x.
(g) Let N_Y(x) = {y}, N_Z(x) = {z}. Every y' in Y other than y is not adjacent to x, so by maximality it has a common neighbour
with x in Z, that is, y' is adjacent to z. So z is adjacent to nine events of Y. They see nothing in N_X(z) (triangle), so |N_X(z)| <= 1 by (d), N_X(z) = {x}. Now x and z
are the only neighbours of each other, against (f).
(h) A neighbour z of x in Z is not adjacent to y (triangle). If z in Z is not adjacent to x, then x and z have a common neighbour in Y by maximality, which is y.
(i) is (d) for S = N_Y(x), T = N_Z(x), which are nonempty by (a) and have no edge between them (triangle). QED

## 3. The list of pair types

For s, t >= 0 write Z(s,t) for the statement: s = 0 or t = 0 or s + t <= 9 or {s,t} = {1,9}. By Lemma 1(d), Z(|S|,|T|) holds whenever there is no edge between S and T.

**Theorem 2.** Let i be an event of A and j another event.
(1) j in A. With l, r, m as above and u_X = l_X + r_X + m_X, for X = B, C:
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
every orbit of names under these exchanges (4 maps for j in A, 2 maps for j in B), and every orbit has exactly one set. If an exchange maps a name to itself, the
corresponding entries of g_q are equal by the same argument, and the model uses the same variable for them.

**The two cases.** G is fixed. Either G has no leaf, or it has at least one. In the first case no pair (i,j) has a leaf among its two events, so
only names without the number 1 among the four degrees of i and j have positive frequency: the 1,646 types. In the second case row 110 (section 4.6) holds, and
all 3,234 types are admitted. "Leaf" means the same in the list and in row 110: a degree 1 in G, not in the support. So the two certificates together cover every realization.
A type outside the list has frequency 0 and, being averages over no pair at all, all its other entries are 0.

