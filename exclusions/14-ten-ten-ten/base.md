# Part "base": averages over up to four events, Gram matrices of a pair of events, first and second projections

Lines: model.py E 107, 109, 116, 191, 159; G 160; I 91, 93, 96, 130, 131, 132, 141, 156.  projections.py E 104, 171, 173, 188, 265, 267; G 177, 274; I 112, 275.
refine.py/twice.py G twice_split:arrow:29.  Result: all 25 lines are valid; no error was found.

Input facts used (numbers as in section 3 of ../14-ten-ten-ten.md): 1 (p_i <= 1/9) for the upper bounds, 3 (9 p_i + p_j <= 1 at distance at least three) for line 112, and
2, 4, 6 (only Hall's condition: s events have at least s neighbours) and 7 for the list of pair types (Lemma 2), on which all equations between different types rest.
The two spectral facts and the degree caps are not used.

## 0. Conventions

[u,v] = 10 Re<u|v>.  The graph is the completed graph; "adjacent" and "neighbour" refer to it.  N_X(i) = neighbours of i in the context X (X not the context of i).
For a set S of events of ONE context: f_S = sum of f_y over y in S (0 for the empty set), P_S = projection onto the span of the g_y, y in S; P_X for the whole context X;
P_z for S = {z}.  An order o = (A,B,C) is one of the six orders of the three contexts.  A root is a pair (o,i) with i in A; there are 60.  Its class is
d(o,i) = (|N_B(i)|, |N_C(i)|).  A partner j lies in A, j != i, or in B.

Av = average over the 60 roots;  Av_A = average over the 540 triples (o,i,j), j in A, j != i;  Av_B = average over the 600 triples (o,i,j), j in B.  Hence

    (0)   Av( sum over j in A, j != i, of h ) = 9 Av_A(h),      Av( sum over j in B of h ) = 10 Av_B(h).

All pairs are ordered pairs and all events are counted with their labels; there are no unordered pairs and so no factors 2 anywhere in this part.

Positivity.  For vectors v_1..v_n of a real or complex space the matrix ([v_a,v_b]) is positive semidefinite, because sum c_a c_b Re<v_a|v_b> = |sum c_a v_a|^2 for real c.
So are averages of such matrices with nonnegative weights, their principal parts, and the matrices obtained by adding up groups of rows and the same groups of columns.

**Lemma 1.**  Let S, T be sets of events, each inside one context.
(a) <f_x|f_y> = 0 for two different events that are not adjacent.
(b) If S and T are disjoint sets of the same context, or lie in different contexts and some event is adjacent to all events of S and T, then the spans of S and T are orthogonal;
    so f_S and P_S u are orthogonal to f_T and P_T v for all vectors u, v.
(c) <psi|f_S> = |f_S|^2 = sum of p_y over S, and P_S psi = f_S.
(d) Let S lie in a context X that does not contain i.  Then P_S f_i = P_{S n N_X(i)} f_i and <f_i|f_S> = <f_i|f_{S n N_X(i)}>.  In particular P_X f_i = P_{N_X(i)} f_i.  Moreover
    <f_S|P_S u> = <f_S|u>, <psi|P_S u> = <f_S|u>, <f_i|P_S f_i> = |P_S f_i|^2, <f_j|P_S f_i> = <P_S f_j|P_S f_i>.
(e) If X does not contain i, then the sum of <f_i|f_y> over y in N_X(i) is p_i.

*Proof.*  (a) Events of one context are orthogonal; nonadjacent events of different contexts are orthogonal by the definition of the completed graph.  (b) In the second case an edge between
S and T would close a triangle with the common neighbour, so (a) applies.  (c) psi is the sum of the f_y of the context of S, and these are orthogonal with |f_y|^2 = p_y;
P_S f_y = f_y for y in S and 0 for the other y of the context.  (d) By (a) f_i is orthogonal to the events of S outside N_X(i); the rest holds because P_S is a selfadjoint projection that
fixes f_S and maps psi to f_S.  (e) p_i = <f_i|psi> = sum of <f_i|f_y> over y in X, and (a). QED

For a root (o,i) put  S_X = f_{N_X(i)},  U_X = P_X f_i  (X = B, C).  By (d) S_X and U_X lie in the span of N_X(i), and by (b) with the common neighbour i

    (1)   S_B, U_B are orthogonal to S_C, U_C.

**Types of pairs.**  For a triple (o,i,j) and a context X the cells T_X^1, T_X^2, T_X^3 are the sets of the events of X other than i, j that are adjacent to i only, to j only, to both.
The type t of the triple consists of: j in A or in B; i, j adjacent or not; the nine numbers |T_X^m| (X = A, B, C in the order o).
The class of i in o is determined by t: |N_X(i)| = |T_X^1| + |T_X^3| (+1 if j is in X and adjacent to i), and in the same way the numbers of neighbours of j.

**Lemma 2 (the list of types).**  Every triple of a completed graph has a type with the following properties.  (All sums over types below run over this list.)
(D) The numbers of neighbours (a,b) of i in the two other contexts satisfy a, b >= 1, a + b <= 10 and (a,b) != (1,1); the same for j.
(S) i, j in A.  With b_m = |T_B^m|, c_m = |T_C^m|:  b_1 > 0 iff c_2 > 0;  b_2 > 0 iff c_1 > 0;  not b_1 = b_2 = c_1 = c_2 = 0;  b_1+b_2+b_3 >= 2, c_1+c_2+c_3 >= 2;
    c_3 + b_1 + b_2 + b_3 <= 10, b_3 + c_1 + c_2 + c_3 <= 10;  not both i and j have a context with a single neighbour.
(E) i in A, j in B adjacent: no common neighbour; |N_C(i)| + |N_C(j)| <= 10; not N_B(i) = {j} and N_A(j) = {i};  if N_B(i) = {j} or N_A(j) = {i} then |N_C(i)| + |N_C(j)| = 10.
(N) i in A, j in B not adjacent: they have m >= 1 common neighbours, all in C; m + |N_B(i)| <= 10, m + |N_A(j)| <= 10, |N_C(i) u N_C(j)| <= 10.

*Proof.*  Hall's condition (fact 6): a set S of events of one context has at least |S| neighbours in every other context.
(D) p_i > 0 and Lemma 1(e) give a, b >= 1.  N_B(i) and N_C(i) are not joined by an edge (triangle), so the neighbours in C of the a events of N_B(i) lie in C - N_C(i): a <= 10 - b.
Let N_B(i) = {y}, N_C(i) = {z}.  By maximality (fact 7) each of the nine other events of C has a common neighbour with i in B, that is, it is adjacent to y; so y has nine neighbours in C
and by a + b <= 10 only one in A, which is i.  Then i is the only neighbour of y in A and y the only one of i in B, and fact 4 gives p_i < p_y < p_i.
(S) If y in T_B^1, then y and j are not adjacent, so by maximality they have a common neighbour z in C; z is not adjacent to i (triangle i, y, z), so z is in T_C^2.  The converse and the
second equivalence follow by exchanging the roles of the contexts and of i, j.  If all four cells were empty, i and j would have the same neighbours, against fact 2.  The next conditions are
Hall's condition for {i,j} and for T_C^3, whose neighbours in B lie outside N_B(i) u N_B(j) (triangle), and the same with B, C exchanged.  The last one is fact 4.
(E) A common neighbour closes a triangle, so N_C(i), N_C(j) are disjoint.  The third condition is fact 4 as in (D).  If N_B(i) = {j}, an event of C not adjacent to i has with i the common neighbour j,
so N_C(j) = C - N_C(i).  (N) Maximality gives a common neighbour, and it lies in the third context.  Hall's condition for the set of the m common neighbours, whose neighbours in B lie outside N_B(i)
(triangle) and in A outside N_A(j).  QED

The list has 13,406 types; exchanging i and j, and for i, j in one context also the names B and C, leaves 4,924 classes of types; each class has one name in the model.
Fact 2 in its stronger form (a path of length three in every case) follows from (S): b_1 > 0 gives a path i - y - z - j.

## 1. The variables

**Averages of n <= 4 events.**  Let c = (c_1..c_n) be names of contexts, e a graph on {1..n} and m a mark: none, one vertex k, or an edge kl of e.  mu(c,e;m) = average over the six orders and over all
n-tuples of DIFFERENT events x_1..x_n, x_k in the context with the name c_k, of 1(x_k ~ x_l exactly for the edges kl of e) times 1, or 10 p_{x_k} = [f_{x_k},f_{x_k}], or [f_{x_k},f_{x_l}].
It does not change if the vertices are renumbered (the tuples are permuted) or the contexts renamed (the six orders are permuted); the model has one variable for every class (34 graphs, 132 variables).

**Pairs.**  For a type t let r_t be its frequency: the average (Av_A or Av_B) of 1_t, the indicator of the triples of type t.  The vectors of a triple are

    psi, f_i, f_j;   f_T for every nonempty cell T;   for every nonempty cell T in a context that contains neither i nor j:  P_T f_i if T consists of neighbours of i, P_T f_j if of neighbours of j.

M_t = average of 1_t times their matrix of products [u,v].  By Lemma 1 its entries are

    [psi,psi] = 10;   [psi,f_i] = [f_i,f_i];   [psi,f_T] = [f_T,f_T];   [psi,P_T f_i] = [f_T,P_T f_i] = [f_i,f_T];   [f_i,P_T f_i] = [P_T f_i,P_T f_i];
    [f_j,P_T f_i] = [P_T f_j,P_T f_i] if T consists of common neighbours, else 0;     the same with i and j exchanged;
    [f_i,f_j] = 0 if i, j are not adjacent;   [f_i,f_T] = 0 if T does not consist of neighbours of i;
    0 between f_T or P_T f and f_T' or P_T' f' for different cells T, T' of one context or with a common neighbour i or j;

and every remaining entry is a variable of the model.  For an adjacent pair there is the further variable e_t = average of 1_t [P_j f_i,P_j f_i], where [P_j f_i,P_j f_i] = 10 |<f_i|f_j>|^2 / p_j.
Types that differ by exchanging i and j, or B and C for i, j in A, share their variables: the exchange permutes the 540 (600) triples.

## 2. model.py

**E exchange:107, 109, 116.**  Let a be a context name, h the number of k with c_k = a, and let s run through the subsets of {k : c_k != a} that contain no edge of e; c' = (c,a) and e_s = e with a vertex n+1
joined to s.  For n <= 3

    (107)  mu(c,e;m) = sum over s of mu(c',e_s;m)
    (109)  10 mu(c,e;-) = sum over k with c_k = a of mu(c,e;k)  +  (10-h) sum over s of mu(c',e_s;n+1)
    (116)  mu(c,e;k) = sum over l with c_l = a, kl in e, of mu(c,e;kl)  +  (10-h) sum over s containing k of mu(c',e_s;k,n+1)          (c_k != a)

*Proof.*  Fix the order and the events x_1..x_n.  There are 10-h further events y in the context a, and averaging over the (n+1)-tuples means averaging over x and then over these y.  The set s of the x_k adjacent to y
contains no edge of e (triangle), so exactly one of the listed patterns occurs: (107).  (109): 10 = sum of 10 p_y over the whole context; h of its events occur among the x_k, the others contribute
(10-h) times their average.  (116): 10 p_{x_k} = sum of [f_{x_k},f_y] over the y of context a that are adjacent to x_k (Lemma 1(e)); split in the same way.  QED

**I exchange:91, 93, 96** (n <= 4).

    (91) mu(c,e;-) >= 0      (93) mu(c,e;k) >= 0 and 10 mu(c,e;-) - 9 mu(c,e;k) >= 0      (96) mu(c,e;k) + mu(c,e;l) - 2 mu(c,e;kl) >= 0 and mu(c,e;k) + mu(c,e;l) + 2 mu(c,e;kl) >= 0 for an edge kl

*Proof.*  They are the averages of the indicator of the pattern times 1; 10 p_{x_k}; 10 (1 - 9 p_{x_k}), nonnegative by fact 1; 10 |f_{x_k} - f_{x_l}|^2; 10 |f_{x_k} + f_{x_l}|^2.  QED

**I profile:130, 131, 132, 141, 156.**  For every type t (averages with 1_t):

    (130) r_t >= 0
    (131) 0 <= av [f_i,f_i] <= (10/9) r_t        (132) 0 <= av [f_j,f_j] <= (10/9) r_t
    (141) 0 <= av [f_T,f_T] <= (10/9) |T| r_t    for every nonempty cell T
    (156) 0 <= 10 r_t - av( sum of [f_x,f_x] over x in {i,j} n X, plus sum of [f_T,f_T] over the cells T in X ) <= (10/9) n_X r_t     for every context X,
          n_X = number of the events of X that are neither i nor j nor adjacent to one of them

*Proof.*  The left differences are averages of 10 p_y or of sums of 10 p_y over a set of events: one root, a cell (Lemma 1(c)), and in (156) the n_X remaining events of X, since the p_y of a context
sum to 1.  The right differences, multiplied by 9, are the averages of the sums of 10 (1 - 9 p_y) over the same events: fact 1.  QED

**E profile:159.**  For a context X that does not contain i:  av 1_t [f_i,f_i] = sum over the cells T in X of neighbours of i of av 1_t [f_i,f_T]  (+ av 1_t [f_i,f_j] if j is in X and adjacent to i); the same for j.
*Proof.*  Lemma 1(e): N_X(i) is the disjoint union of these cells (and {j}).  QED

**G profile:160.**  The block of the type t is M_t.
*Proof.*  M_t is an average of matrices of products with weights 1/540 or 1/600, hence positive semidefinite, and the entries are those of section 1.  QED

**E link:191.**  Fix the kind of the pairs: i, j in A; or i in A, j in B not adjacent; or adjacent.  Let q be one of the quantities

    1;  [f_i,f_i];  [f_j,f_j];  [f_i,f_j] (adjacent);  [f_T,f_T];  [f_i,f_T] (T neighbours of i);  [f_j,f_T] (T neighbours of j);  [f_T,f_T'] (cells of different contexts without a common root),

where T, T' are given by their context and their number m = 1, 2, 3, and let T_1..T_k be further cells given in this way, possibly equal, k <= 2 for the first four q, k <= 1 for the next three, k = 0 for the last.  Then

    sum over the types t of this kind of |T_1|...|T_k| av(1_t q)  =  L,

where L is the same average expressed by the mu.  Write q as a sum over events (sum over y in T of 10 p_y or of [f_i,f_y]; sum over adjacent y in T, y' in T' of [f_y,f_y']) and each |T_h| as the sum of 1 over z_h in T_h.
In every term the events z_h may coincide with each other or with y, y' if they lie in the same cell.  Listing the different events i, j, x_3, x_4 of a term, the sum over a further event of a context in which h events
have been chosen is 10-h times the average, split into the adjacency patterns whose part at i, j is the one of the cell.  So  L(c,e;m | T_1,T_2..T_k) = s L(c,e;m | T_2..T_k) + (10-h) sum over patterns of L(c',e_s;m | T_2..T_k),
s = number of the x_3, x_4 so far that lie in T_1, with L(c,e;m | nothing) = mu(c,e;m), and a factor 10-h for each of y, y'.
*Proof.*  Both sides are the average of |T_1|...|T_k| q over all pairs of the given kind; on the left the pairs are sorted by type (Lemma 2: all types are in the list), on the right by the pattern of the at most four
different events.  In [f_T,f_T'] pairs y, y' that are not adjacent contribute 0.  QED

## 3. projections.py

**E identify:104.**  Let s be the exchange of i and j, or (i, j in A) of the names B and C, or both, and suppose that s maps the type t to itself.  Then M_t does not change if its rows and columns are permuted
as follows, in all vectors, and the rows say this entry by entry. Exchange of i and j: f_i <-> f_j and T_X^1 <-> T_X^2 for i, j in A; for i in A, j in B it is f_i <-> f_j, T_A^2 <-> T_B^1, T_C^1 <-> T_C^2. Exchange of the names B and C: T_B^m <-> T_C^m.
*Proof.*  (o,i,j) -> (o,j,i), respectively (o,i,j) -> ((A,C,B),i,j) and for i in A, j in B (o,i,j) -> ((B,A,C),j,i), is a permutation of the triples; it maps the triples of type t onto themselves and permutes the vectors.  QED
(334 of the 4,924 names have such a symmetry.)

**I pair_block:112.**  For a type t of two events i, j of A without common neighbour:  10 r_t - 9 av 1_t [f_i,f_i] - av 1_t [f_j,f_j] >= 0, and the same with i, j exchanged.
*Proof.*  The left side is the average of 1_t 10 (1 - 9 p_i - p_j).  Two events of one context without a common neighbour have distance at least three: fact 3.
(Direct proof: with E = F - 3/2 - (3/2)|psi><psi| one has E psi = 0 and 4|E g_i|^2 = 1 - 9 p_i, and <g_i|E|g_j> = -(3/2)<g_i|psi><psi|g_j> since <g_i|P_X|g_j> = 0 for every context X.
As E psi = 0, the Cauchy-Schwarz inequality for E g_i and g_j - <psi|g_j> psi gives (9/4) p_i p_j <= (1/4)(1 - 9 p_i)(1 - p_j), that is 9 p_i + p_j <= 1.)  QED

**G edge_energies:274, I edge_energies:275.**  For a type t of adjacent i in A, j in B:

    (274)  average of 1_t [ [f_j,f_j], [f_i,f_j] ; [f_i,f_j], [P_j f_i,P_j f_i] ]  is positive semidefinite          (275)  av 1_t [f_i,f_i] - e_t >= 0

*Proof.*  (274) is the matrix of products of f_j and P_j f_i, because <f_j|P_j f_i> = <f_j|f_i>.  (275) is the average of 1_t 10 |f_i - P_j f_i|^2.  QED

**Sums over the partners of a root.**  For a class d let 1_d be the indicator of the roots of class d, v_0..v_5 = psi, f_i, S_B, S_C, U_B, U_C, and  W_xy(d) = Av( 1_d [v_x,v_y] ).
For every partner j the set N_X(i) is the disjoint union of the cells T_X^1, T_X^3 (and {j} if j is in X and adjacent to i).  So S_X is the sum of the f_T over these cells (plus f_j), and if j is not in X,
U_X is the sum of the P_T f_i.  As v_x does not depend on j,

    (2)   W_xy(d) = sum of Av_A( 1_t [v_x,v_y] ) over the types t with j in A and class d of i
                  = sum of Av_B( 1_t [v_x,v_y] ) over the types t with j in B and class d of i           (x, y != 4 in the second line)

and both lines are sums of entries of the M_t.

**E grouped:171.**  The difference of the two lines of (2), for x, y in {0,1,2,3,5}.

**E grouped:173.**  For x = 0..5:   W_x0(d) = W_x1(d) + 9 sum over t (j in A) of Av_A( 1_t [v_x,f_j] )     and     W_x0(d) = 10 sum over t (j in B) of Av_B( 1_t [v_x,f_j] ),
in both cases t with class d of i, and in the second one [U_B,f_j] is written as [f_i,f_j].
*Proof.*  psi is the sum of all f_j, j in A, and also of all f_j, j in B; use (0).  For j in B: <P_B f_i|f_j> = <f_i|f_j>.  QED

**G grouped:177.**  Let X = A or B.  Divide the pairs (i,j), j in X, j != i, into groups g by: adjacent or not; number of common neighbours in each context; the two numbers of neighbours of j.  Let F_g = sum of the f_j over the j in the
group g.  The block of d and X is Av( 1_d * matrix of products of f_i, S_B, S_C, U_B, U_C and all F_g ).
*Proof.*  Positivity is clear.  The entries of the first five vectors are W_xy(d), taken from the first line of (2).  [v_x,F_g] is the sum of [v_x,f_j] over the j of the group, so by (0) its average is 9 (X = A) or 10 (X = B) times
the sum of av( 1_t [v_x,f_j] ) over the types t of the group; [U_B,f_j] = [f_i,f_j] for j in B.  Different F_g are orthogonal, since all f_j lie in one context, and |F_g|^2 is the sum of the p_j.  QED

**E sum_projections:188.**  For {X,Y} = {B,C} (two orders) and v = S_X or U_X:   9 sum over t of Av_A( 1_t [v,P_Y f_j] ) = sum over t of Av_A( 1_t [v,psi] ),  t with j in A and class d of i,
where P_Y f_j is the sum of the P_T f_j over the cells T = T_Y^2, T_Y^3 of neighbours of j.
*Proof.*  The sum of P_Y f_j over j in A, j != i, is P_Y(psi - f_i) = psi - U_Y, and v is orthogonal to U_Y by (1).  Use (0) on the left.  QED

**E through_cell:267.**  Let (V,X) = (A,B), (A,C) or (B,C), m = 1 or 3, and delta = 1 if V = A, 0 if V = B.  Consider the events i in A of class d, z in N_X(i), j in V, j != i, with j adjacent to z (m = 3) or not (m = 1), that is, z in T_X^m(i,j).
For the seven quantities (for m = 1 only the first five)

    1,   [f_i,f_i],   [f_z,f_z],   [f_i,f_z],   [P_z f_i,P_z f_i],   [f_j,f_z],   [P_z f_i,P_z f_j]

the sums over j and z are computed in two ways.
 First the pair (i,j), with T = T_X^m(i,j):  the sums over z in T are  |T|, |T| [f_i,f_i], [f_T,f_T], [f_i,f_T], [P_T f_i,P_T f_i], [f_j,f_T], [P_T f_i,P_T f_j].
 First the pair (i,z), with k = |N_V(z)|:  the sums over j are  n, n [f_i,f_i], n [f_z,f_z], n [f_i,f_z], n [P_z f_i,P_z f_i]  with n = k - delta (m = 3) or n = 10 - k (m = 1),  and for m = 3
      [f_z,f_z] - delta [f_i,f_z]   and   [f_i,f_z] - delta [P_z f_i,P_z f_i].
The rows say that (10 - delta) times the sum over the types of (i,j) of the averages of the first list equals 10 times the sum over the adjacent types of (i,z) of the averages of the second list.  (z is taken as a partner in the second
context of an order; for X = C this is the order (A,C,B), in which the class of i is d reversed.)
*Proof.*  First list: the events of T are orthogonal to each other, P_T = sum of the P_z.  Second list: i is adjacent to z, so for V = A it is one of the k neighbours of z and has to be left out for m = 3, and it is not among the
10 - k others.  The sum of f_j over the j in V adjacent to z is psi minus events orthogonal to f_z, so the sum of [f_j,f_z] over j != i is [psi,f_z] - delta [f_i,f_z] with [psi,f_z] = [f_z,f_z].  In the same way the sum of P_z f_j is
P_z psi - delta P_z f_i = f_z - delta P_z f_i, and [P_z f_i,f_z] = [f_i,f_z].  The factors are those of (0).  QED

**E through_cell:265.**  Let i, j in A, T = T_B^3 the common cell in B, n = |T| > 0, and w(t) the list of the averages with 1_t of
n, n [f_i,f_i], [f_T,f_T], [f_i,f_T], [P_T f_i,P_T f_i], [f_j,f_T], [P_T f_i,P_T f_j], [P_T f_j,P_T f_j], n [f_j,f_j].  If t' is the type of (o,j,i), then w(t) = w(t') with the entries in the order 1, 9, 3, 6, 8, 4, 7, 5, 2.
*Proof.*  Exchange i and j.  QED  (The rows that remain belong to types with a symmetry; each is n or 1 times the difference of two variables that identify:104 also equates.)

## 4. Second projections: G twice_split:arrow:29

For a root (o,i) and {X,Y} = {B,C} put  T_X = P_Y S_X,  V_X = P_Y U_X  and let v_0..v_8 = f_i, S_B, S_C, U_B, U_C, T_B, T_C, V_B, V_C;  G(d) = Av( 1_d [v_x,v_y] ).  Let R be S_X or U_X.  Then

    (3)  [P_Y R,f_i] = [R,U_Y] = 0,   [P_Y R,S_Y] = [R,S_Y] = 0,   [P_Y R,U_Y] = [R,U_Y] = 0          (by (1))
    (4)  [P_Y R,R'] = [P_Y R,P_Y R']  for R' = S_X, U_X
    (5)  [S_X,T_X] = [T_X,T_X] = sum over j in N_X(i) of [S_X,P_Y f_j]

(5) holds since S_X is the sum of the f_j, j in N_X(i); by (0) its average is 10 times the sum of Av_B( 1_t [S_X,P_Y f_j] ) over the types t of adjacent pairs i, j in the order (A,X,Y) with class (|N_X(i)|,|N_Y(i)|) of i, and there
S_X = f_j + f_{T_X^1} and P_Y f_j = P_{T_Y^2} f_j.  So the entries of G(d) are: the W_xy(d) for the first five vectors; the zeros (3); the numbers (5); and the remaining averages, which are taken as new variables, with one variable for the two
equal entries in (4):  [S_X,V_X] = [T_X,V_X],  [U_X,V_X] = [V_X,V_X],  and [T_B,T_C], [T_B,V_C], [V_B,T_C], [V_B,V_C].  If the two numbers of the class d are equal, exchanging the names B and C permutes the roots of class d; then two
entries that this exchange permutes have the same variable.  Classes d > reversed d (lexicographic order) are left out; they give the same conditions with B and C exchanged.

The blocks of the class d are the averages with 1_d of the matrices of products of

    (i)  v_0..v_8, the sums F_g of the f_j over the groups g of the partners j in A, j != i, and f_i once more.  Groups: min(2, number of common neighbours in B), min(2, the same in C), numbers of neighbours of j.
    (ii) for X = B, and for X = C if the two numbers of d differ:  f_i, S_X, S_Y, U_X, U_Y, T_X, T_Y, V_Y and the sums F_g of the f_j over the groups g of the j in X.  Groups: adjacent to i or not, number of common neighbours in Y.

*Proof.*  Positivity is clear.  The vectors F_g (and f_i in (i)) are orthogonal to each other, since they are sums over disjoint sets of events of one context, and |F_g|^2 is the sum of the p_j.  The products with the leading vectors, summed over the group with
the factors 9 or 10 of (0), are averages of products in the pair (i,j):
 (i)  [P_Y R,f_j] = [R,P_Y f_j] for R = S_X, U_X, where R is the sum of the f_T, respectively P_T f_i, over the cells T of neighbours of i in X and P_Y f_j the sum of the P_T' f_j over the cells T' of neighbours of j in Y; the products of
      f_i, S_B, S_C, U_B, U_C with f_j are those of grouped:177.
 (ii) for j in X one has [P_X u,f_j] = [u,f_j].  So [U_X,f_j] = [f_i,f_j], [T_Y,f_j] = [S_Y,f_j], [V_Y,f_j] = [U_Y,f_j], and [T_X,f_j] = [S_X,P_Y f_j]; the products of f_i, S_X, S_Y, U_Y with f_j are entries of the pair.
      (V_X is left out because [V_X,f_j] = [U_X,P_Y f_j] is not an entry of the pair matrix.)  QED

## 5. Special cases

* Equal degree classes and exchanged contexts: (a) types with a symmetry (334 names) are averaged over all orientations of the pair, which is exactly what identify:104 says; (b) in section 4 the class (k,k) contains every such event twice,
  once for each order of B and C, with equal weight, so the identification of the new variables is an identity and not an extra assumption.
* Ordered and unordered pairs: every average runs over ordered pairs and all six orders; the factors 9, 10 and 10-h are numbers of events only.
* Events with a single neighbour: S_X = f_y, U_X = P_y f_i; nothing in the proofs changes.  The two exclusions for them in Lemma 2 use fact 4.
* Empty cells: their vectors are 0 and are left out; the factor |T| = 0 removes the term.  An empty rest in (156) gives 0 <= ... <= 0, which is correct because then the listed p_y sum to 1.  Classes d without events give the zero matrix.
* Clipped classes: only the groups min(2, .) in (i).  Any partition of the partners into groups is allowed.
* Pairs without common neighbours occur only in the same context (Lemma 2 (N)); there fact 3 applies, and all other rows hold without change.

## 6. How it was confirmed

All scripts are in search/minimality_work/round10/elementary/review/base/ and use the stored model only as data.  They were run with one thread.

1. types_own.py: own enumeration of the list of Lemma 2; it equals the list of the model (13,406 types, 4,924 names).  types_walk.py, types_random.py: random maximal triangle-free graphs with facts 2, 4 and Hall's condition, tested on the graph itself;
   see the numbers below; no pair outside the list.
2. entries.py, check_forms.py: every stored row was compared with a form written down from the statements above (variables only by their definition in evalmodel.py), as integer vectors, modulo the equalities identify:104.
   All 134,368 rows of the 25 lines agree.  This covers all types, classes and shapes.
3. check_num.py: the vectors f_k were built from the matrix F in an indefinite space C^30, all projections as matrices; every row that is not trivially zero was compared with the direct value of the witness, equations separately for the part of every pair type.
4. check_types.py: the same comparison for every one of the 4,924 names on synthetic graphs that contain a pair of this type, for every row and every type in it.
5. mutations.py: after changing one coefficient by one unit in each of the 25 lines the comparison of 3. reports all 25.

Results of 3: 103 graphs (57 of graphs2.txt, 20 of graphs.txt, 26 random ones with a single-neighbour event), no failure.
Results of 4: 422 synthetic graphs contain every one of the 4,924 named types; no failure, largest deviation 1.8e-13. In the 19 lines that belong to single types nearly all rows were met with a nonzero value. Not met with one:
22 of the 3,350 rows of identify:104, 1,042 of the 29,544 rows of profile:156, 457 of the 570,668 pairs (row, type) of link:191 and 86 of the 153,578 of through_cell:267 (summary_types.txt).

## 7. What rests on trust

* Facts 1, 2, 3, 4, 6, 7 as input (proved elsewhere); Lemma 2 needs 2, 4, 6 (Hall), 7.  Facts 1 and 3 have the short proofs indicated at line 112 (4|E g_i|^2 = 1 - 9 p_i >= 0 is Lemma 1.1).
* That the stored rows are the rows of the model used by the checker of the certificate. For the write-up they were built again (search/ten_ten_ten/second/rows.py): identical.
