# Part "words": edge_commutator.py and rootwords.py

Result. All code lines of this part are valid, and so are the lines 82, 85, 140 (edge_commutator.py) and root:161 (rootwords.py), which have no
multiplier in the certificates. (The first verification program uses all rows to find variables that vanish; for this it needs root:161 in the case with a single neighbour. The second program does not.) Apart from the setting (orthonormal contexts of exactly ten events, psi in the span of each, zeros of the completed graph, no triangle) the only
scalar input is F <= 41/20 on the orthogonal complement of psi (fact 8). It is used in one of the six blocks per class of line matrix:136, see 2.3(ii) and
section 3. The facts 2, 4, 6, 7 enter only through the list of pair types: every sum over partners below is written in the model as a sum over the pair types of the
list, so the list must contain every type that occurs. The bound p <= 1/9 is not used.

## 0. Notation and common facts

### 0.1 Notation

s_i = sqrt(p_i). The unit vectors g_i are taken with phases such that <g_i|psi> = s_i (g_i = f_i/s_i). i ~ j means neighbours in the completed graph.

Take an order (A,B,C) of the three contexts and an event i of A. A, B, C also denote the projections onto the contexts, F = A+B+C. Put g = g_i and

    N_B, N_C = sets of neighbours of i in B and in C,   d = (d_1,d_2) = (|N_B|,|N_C|) = class of i,   d' = (d_2,d_1),
    u = Bg,  v = Cg,  z = CBg = Cu,  w = BCg = Bv,  U = u - Au,  V = v - Av,
    T = (2F-3)^2,   D = T - 9 |psi><psi|     (D is the operator called 4E^2 in the notes).

For a number Y = Y(A,B,C,i) let

    [Y]_d = (1/60) sum of Re Y over the six orders (A,B,C) and those i of A that have class d.

Exchange rule: interchanging the names B and C permutes the six orders and turns d, u, z, U into d', v, w, V. So [Y]_d = [Y*]_{d'}, where Y* arises from
Y by exchanging B and C. A real matrix ([Y_ab]_d) is positive semidefinite if (Y_ab) is a Gram matrix for every (A,B,C,i): it is an average with nonnegative weights
of real parts of positive semidefinite Hermitian matrices, and the real part (Y + conj Y)/2 of such a matrix is positive semidefinite.

### 0.2 The averages that occur, and the variables

    r_d = [1]_d,   t_d = [10 p_i]_d,   e_d = [100 p_i^2]_d,   q_d = [|u|^2]_d,   m_d = [10 p_i |u|^2]_d,   Q_d = [(sum_{y in N_B} 10 p_y) |u|^2]_d,
    K_d = [|Au|^2]_d,   J_d = [<Au|Av>]_d,   C_d = [|z|^2]_d,   X_d = [<z|w>]_d,   a_d = [<Au|z>]_d,   b_d = [<Au|w>]_d,
    k_d = [sum_{j in A, j not i} <u|g_j><g_j|D|g>]_d,   R_d = [sum_{j in A, j not i} |<g_j|D|g>|^2]_d.

By the exchange rule r, t, e, J, X take the same value at d and d', and

    [|v|^2]_d = q_d',  [|Av|^2]_d = K_d',  [|w|^2]_d = C_d',  [<Av|w>]_d = a_d',  [<Av|z>]_d = b_d'.

C_d, X_d, a_d, b_d and e_d/2 are variables of the model. The other ones are sums of variables over the pair types whose first event has class d. A pair (i,j) of
the same context has weight 1/540 and a pair of different contexts 1/600, while a root has weight 1/60, hence the factors 9 and 10:

    q_d = 10 sum of "square" over the edge types,  since |u|^2 = sum_{j in B} |<g_j|g>|^2;      m_d = 10 sum of "energy";      Q_d = 8 "qm";
    K_d = "diag"_d + 9 sum of "norm",              since |Au|^2 = sum_{j in A} |<g_j|u>|^2 and the term j = i is <g|u>^2 = |u|^4;
    J_d = "diag_mix"_d + 9 sum of "mix",           since <Au|Av> = sum_{j in A} <u|g_j><g_j|v> and the term j = i is |u|^2 |v|^2;
    k_d = 9 sum of "path_mix",    R_d = 9 sum of "path_norm".

Terms with <g_j|u> are left out if i and j have no common neighbour in B; they vanish.

### 0.3 Facts

(F1) A, B, C fix psi, because psi lies in the span of every context. So F psi = 3 psi, T psi = 9 psi, D psi = 0, sum_{j in X} s_j g_j = psi and sum_{j in X} p_j = 1
for each context X, and <psi|Wg> = s_i for every product W of the projections A, B, C.

(F2) <g_j|g_i> = 0 unless i = j or i ~ j. So u is a combination of the g_j with j in N_B, and v one of the g_k with k in N_C.

(F3) If i in A and j in B are neighbours, then <g_j|C|g_i> = sum_{k in C} <g_j|g_k><g_k|g_i> = 0, since no k is a neighbour of both. The same holds for every pair of
neighbours and the third context. Consequences: the events in N_B are orthogonal to those in N_C, so N_B and N_C together form an orthonormal set. <u|v> = 0,
<g|z> = <v|u> = 0, <g|w> = <u|v> = 0, <u|w> = <u|v> = 0, <v|z> = <v|u> = 0. <g_j|w> = <g_j|C|g> = 0 for j in N_B, and <g_k|z> = <g_k|B|g> = 0 for k in N_C.
With <g|U> = <g|V> = <psi|U> = <psi|V> = 0 this gives, up to complex conjugation,

    <u|U> = <U|U> = |u|^2-|Au|^2,   <v|V> = <V|V> = |v|^2-|Av|^2,   <u|V> = <U|v> = <U|V> = -<Au|Av>,   <u|z> = |z|^2,   <v|w> = |w|^2,
    <U|z> = |z|^2-<Au|z>,   <U|w> = -<Au|w>,   <V|z> = -<Av|z>,   <V|w> = |w|^2-<Av|w>.

(F4) Let x, y be in the span of a context X and let Y, Z be the other two contexts. Then

    <x|T|y> = <x|y> + 4 <Yx|Zy> + 4 <Zx|Yy>.

Indeed (2F-3)x = -x + 2Yx + 2Zx, and in <(2F-3)x|(2F-3)y> the terms -2<x|Yy> - 2<Yx|y> + 4<Yx|Yy> cancel because <x|Yy> = <Yx|y> = <Yx|Yy>; the same for Z.
For x = y = g_j, an event, <Yg_j|Zg_j> = 0 by (F3). So |(2F-3)g_j| = 1 for every event g_j, that is <g_j|T|g_j> = 1 and <g_j|D|g_j> = 1 - 9 p_j.
Since F commutes with |psi><psi| and T psi = 9 psi, D = (1-|psi><psi|) T (1-|psi><psi|) is positive semidefinite.

(F5) ATg = g + 4A(z+w). This is (F4) with X = A, x running over A and y = g: <x|T|g> = <x|g> + 4<Bx|Cg> + 4<Cx|Bg> = <x|g> + 4<x|w> + 4<x|z>.
So ADg = g + 4A(z+w) - 9 s_i psi, and for j in A, j not i: <g_j|D|g_i> = 4<g_j|(BC+CB)|g_i> - 9 s_i s_j. This is the number whose square and products enter the
variables "path_norm" and "path_mix".

(F6) Trace bound. Let g_1, ..., g_n be orthonormal vectors, M = S*S >= 0 and x = sum c_j g_j. With r_j = S g_j Lagrange's identity gives

    (sum_j <g_j|M|g_j>) |x|^2 - <x|M|x> = sum_{j<l} | conj(c_l) r_j - conj(c_j) r_l |^2 >= 0.

Hence M <= (sum_j <g_j|M|g_j>) 1 as quadratic forms on the span of g_1, ..., g_n.
  (a) On the span of n events of one context, or of N_B and N_C together (n = d_1+d_2): T <= n, by (F4).
  (b) On the span of a set N of events of one context: D <= sum_{y in N} (1 - 9 p_y), by (F4).
  (c) On the span of a whole context X: D <= 1 - |psi><psi|. By (F4) and since X has ten events, the sum of <g_j|D|g_j> over X is 10 - 9 = 1.
      So <x|D|x> = <x'|D|x'> <= |x'|^2 = |x|^2 - |<psi|x>|^2 for x in the span of X and x' = x - <psi|x> psi, which lies in the span of X too; D psi = 0.

## 1. edge_commutator.py

### 1.1 Line 68 (636 Gram blocks S(d,h), d <= h, one for each pair of classes that two neighbours can have)

For i in A and j in N_B let class(j) = (number of neighbours in A, number in C) and

    c = c(i,j) = ( <g_j|g>, s_i s_j, <g_j|U>, <g_j|V>, <g_j|z> ).

Statement. S(d,h) = 10 [ sum_{j in N_B, class(j) = h} Re(conj(c) c^T) ]_d.
It is positive semidefinite as an average of sums of the matrices Re(conj(c) c^T) = Re(c)Re(c)^T + Im(c)Im(c)^T. The entries are variables by definition:
S_00 = 100 "square"(d,h), S_01 = 10 [the pair variable 10 Re <f_i|f_j>], S_11 = 2 "half_product"(d,h), and S_ab = 10 "edge_comm"(d,h,a,b) for b >= 2.
For d = h the model uses one variable for two entries that agree by the next lemma: S_04 = -S_03, S_14 = -S_13, S_24 = -S_23, S_44 = S_33.

Reversal lemma. Read the same edge from the other side: order (B,A,C), root j, partner i. The vector becomes

    ( conj c_0, conj c_1, conj c_2, -conj c_4, -conj c_3 ).

Proof. <g_j|C|g_i> = 0 by (F3), A g_i = g_i and B g_j = g_j. So c_2 = <g_j|(1-A)B|g_i> = <g_j|g_i> - <g_j|AB|g_i>, c_3 = <g_j|(1-A)C|g_i> = -<g_j|AC|g_i> and
c_4 = <g_j|CB|g_i>. Exchanging the roles of (i,A) and (j,B) gives <g_i|g_j> - <g_i|BA|g_j> = conj c_2, -<g_i|BC|g_j> = -conj c_4 and <g_i|CA|g_j> = -conj c_3.  QED

The map (A,B,C;i,j) -> (B,A,C;j,i) is a bijection of the set of all (order, pair of neighbours in the first two contexts), so with the permutation tau = (3 4) and the signs
sigma = (1,1,1,-1,-1) one has S(h,d)_ab = sigma_a sigma_b S(d,h)_{tau a, tau b}. This is the lemma used for d = h, and it defines S(h,d) for d < h. Put

    G_d = sum over all classes h of S(d,h) = 10 [ sum_{j in N_B} Re(conj(c) c^T) ]_d.

### 1.2 Line 83 (three equations for each of the 44 classes)

    (G_d)_02 = 10 (q_d - K_d),     (G_d)_03 = -10 J_d,     (G_d)_04 = 10 C_d.

Proof. conj(c_0) = <g|g_j> vanishes for j in B outside N_B. So the sum over j in N_B of conj(c_0) c_b is the sum over all of B, that is <u|U>, <u|V>, <u|z> for b = 2, 3, 4.
These are |u|^2-|Au|^2, -<Au|Av> and |z|^2 by (F3).  QED

### 1.3 Line 84 (one equation) and line 85 (one equation, no multiplier)

    sum_d a_d = sum_d X_d     and     sum_d b_d = sum_d X_d.

Proof. For every product W of projections the sum of <g_i|W|g_i> over i in A is tr(AW). So 60 sum_d a_d = sum over the orders of Re tr(A BACB), 60 sum_d b_d = sum of Re tr(A BABC) and
60 sum_d X_d = sum of Re tr(A BCBC). By cyclic rotation ABACB -> BABAC and ABCBC -> BCBCA, so all three words have the form xyxyz with x, y, z the three contexts in some order,
and the sum over all six orders is the same.  QED

### 1.4 Line 107 (24 Gram blocks, one for each class d <= d')

Statement. Let P = 1 - sum_{j in N_B or N_C} |g_j><g_j|, an orthogonal projection by (F3), and x = (g, s_i psi, U, V, z, w). The block is 10 [ <x_a|P|x_b> ]_d, hence positive semidefinite.

Proof of the entries. Pg = g - u - v. By (F1) and (F3), in the order g, s_i psi, U, V, z, w, the first row <g-u-v|x_b> is

    10(r_d - q_d - q_d'),  -t_d,  10(K_d + J_d - q_d),  10(K_d' + J_d - q_d'),  -10 C_d,  -10 C_d'

(second entry: p_i(1-1-1); third: -<u|U>-<v|U>; fifth: -<u|z>). The Gram matrix of the other five vectors is

    psi:  t_d, 0, 0, t_d, t_d;   U:  10(q_d-K_d), -10 J_d, 10(C_d-a_d), -10 b_d;   V:  10(q_d'-K_d'), -10 b_d', 10(C_d'-a_d');   z:  10 C_d, 10 X_d;   w:  10 C_d'

(upper triangle, row by row). From it the products of the components along the g_j, j in N_B, and along the g_k, k in N_C, are subtracted. For j in N_B the components are
<g_j|s_i psi> = s_i s_j, <g_j|U>, <g_j|V>, <g_j|z> and <g_j|w> = 0, so the matrix to subtract is (G_d)_ab, 1 <= a,b <= 4, at the positions of (s_i psi, U, V, z). By the exchange
rule the matrix for N_C is (G_d')_ab, 1 <= a,b <= 4, at the positions of (s_i psi, V, U, w); here <g_k|z> = 0. This is the block of the code.  QED

### 1.5 Line 120 (44 Gram blocks N_d)

Statement. For j in B outside N_B put e(j) = ( <g_j|w>, s_i s_j, <g_j|U>, <g_j|V>, <g_j|z> ). Then N_d = 10 [ sum_{j in B, j not in N_B} Re(conj(e) e^T) ]_d, positive semidefinite.

Proof of the entries. (N_d)_ab for 2 <= a <= b <= 4 is 10 "nonedge_comm"(d,a,b) by definition. For the first row the sum may be extended to all of B, because <g_j|w> = 0 for j in N_B.
Since w is in the span of B it equals <w|w>, <w|s_i psi>, <w|U>, <w|V>, <w|z>, that is

    10 C_d',   t_d,   -10 b_d,   10(C_d' - a_d'),   10 X_d.

In the second row the sum over all of B is s_i<psi|s_i psi>, s_i<psi|U>, s_i<psi|V>, s_i<psi|z> = p_i, 0, 0, p_i, and the sum over N_B is (G_d)_1b. So the entries are
t_d - (G_d)_11, -(G_d)_12, -(G_d)_13, t_d - (G_d)_14.  QED

### 1.6 Line 134 (44 Gram blocks)

Statement. With y = (g, v, U, V, z) the block is 10 [ <y_a|(1-B)|y_b> ]_d, positive semidefinite.

Proof of the entries. <y_a|y_b> - <By_a|By_b> with Bg = u, Bv = w and the products in (F3): the first two rows are

    10(r_d-q_d),  10 q_d',  10(K_d-q_d),  10 J_d,  -10 C_d;        10(q_d'-C_d'),  10(b_d-J_d),  10(q_d'-K_d'-C_d'+a_d'),  -10 X_d.

In the lower corner (U, V, z) the matrix 10 [<By_a|By_b>]_d is the sum over all j in B, i.e. over the neighbours and the other events, (G_d)_ab + (N_d)_ab. It is subtracted from
10(q_d-K_d), -10 J_d, 10(C_d-a_d); 10(q_d'-K_d'), -10 b_d'; 10 C_d.  QED

### 1.7 Line 139 (three equations; line 140, without a multiplier, is similar)

    sum_d ( (N_d)_a3 + (N_d)_a4 - (N_d)_a0 ) = 0     for a = 0, 1, 2.

Proof. Let i in A and j in B be different and not neighbours, so <g_j|g_i> = 0. With e = e(j) as in 1.5

    e_0 = <g_j|C|g_i>,   e_1 = s_i s_j,   e_2 = -<g_j|AB|g_i>,   e_3 = e_0 - <g_j|AC|g_i>,   e_4 = <g_j|CB|g_i>.

Read from the other side (order (B,A,C), root j, partner i) the vector is e* = (conj e_0, conj e_1, conj e_2, conj(e_0-e_4), conj(e_0-e_3)): for instance
e*_2 = -<g_i|BA|g_j> = conj e_2, e*_3 = <g_i|C|g_j> - <g_i|BC|g_j> = conj(e_0 - e_4) and e*_4 = <g_i|CA|g_j> = conj <g_j|AC|g_i> = conj(e_0-e_3).
In the sum over all orders and all such pairs we may replace e by e*. For a <= 2 this turns Re(conj(e_a) e_3) into Re(e_a conj(e_0-e_4)) = Re(conj(e_a)(e_0-e_4)). So the sums of (N_d)_a3 and of
(N_d)_a0 - (N_d)_a4 over d agree.  QED
For a = 1 the row is empty (0 = 0 after inserting 1.5 and the reversal lemma), for a = 0 it is line 84 again. Line 140 is the same argument for |e_3|^2 against |e_0-e_4|^2:
sum_d ( N_33 - N_44 + 2 N_04 - N_00 ) = 0.

## 2. rootwords.py

### 2.1 Words

A word in the letters a, b, c stands for the product of the projections A, B, C, and [W]_d = [<g|W|g>]_d. Equal neighbouring letters are merged (projections), letters a at both ends are dropped
(Ag = g), a word and its reversal have the same real part (the projections are Hermitian), and [W]_d = [W*]_d' with b and c exchanged (exchange rule). [bc]_d = 0 by (F3). With these rules the words
"", b, bab, bac, bcb, bcbc are r_d, q_d, K_d, J_d, C_d, X_d; every other reduced word is a variable of its own ("word"). For words V, W the average [<Vg|M|Wg>]_d of a polynomial M in the projections is the
combination of words [V^rev M W]_d.

### 2.2 Lines link:224, link:225 (one equation per class each) and link:238 (six per class)

    a_d = [bacb]_d,      b_d = [babc]_d,      (G_d)_ab + (N_d)_ab = 10 [ <x_a|B|x_b> ]_d   for 2 <= a <= b <= 4,  x_2 = U = (b-ab)g,  x_3 = V = (c-ac)g,  x_4 = z = cb g.

Proof. <Au|z> = <ABg|CBg> = <g|BACB|g>, <Au|w> = <ABg|BCg> = <g|BABC|g>. In the third equation both sides are 10 [ sum_{j in B} conj<g_j|x_a> <g_j|x_b> ]_d, on the left split into the neighbours j of i and
the other events of B.  QED

### 2.3 Line matrix:136 (144 Gram blocks, six for each class d <= d')

(i) The 15 reduced words W of length at most 3 that do not end in a (the empty word included). Block 10 [V^rev W]_d - t_d. It equals 10 [ <Vg|(1-|psi><psi|)|Wg> ]_d because <Vg|psi><psi|Wg> = p_i by (F1): Gram matrix of the
components of the vectors Wg orthogonal to psi.

(ii) The 7 words "", b, c, ab, cb, ac, bc. Block 410 [V^rev W]_d - 200 [V^rev F W]_d + 19 t_d. It equals

    200 [ <Vg| (41/20) - F + (19/20)|psi><psi| |Wg> ]_d.

F commutes with |psi><psi| because F psi = 3 psi. The operator in the middle is 41/20 - 3 + 19/20 = 0 on psi and 41/20 - F on the orthogonal complement of psi. So it is positive semidefinite if and only if
F <= 41/20 on that complement. THIS IS THE ONLY PLACE WHERE THE BOUND F <= 41/20 (fact 8) IS USED. Only the upper bound is used, no lower bound for F.

(iii), (iv), (v) One block for each context X in {A, B, C}, with the vectors g, ABg, ACg for A, the vectors Bg, BCg for B and Cg, CBg for C; all of them lie in the span of X. Block 10 [<x|y>]_d - 10 [<x|T|y>]_d + 8 t_d.
It equals 10 [ <x|(1 - |psi><psi| - D)|y> ]_d, because <x|T|y> = <x|D|y> + 9 p_i. The form 1 - |psi><psi| - D is positive semidefinite on the span of X by (F6)(c): the ten diagonal entries of D in the basis X sum to 1.
By (F4) the entries are 8 t_d - 40 [ <Yx|Zy> + <Zx|Yy> ]_d, with Y, Z the two contexts other than X.

(vi) The vectors u, v. Block (d_1+d_2) [<x|y>]_d - [<x|T|y>]_d. Both vectors lie in the span of the orthonormal set N_B and N_C of d_1+d_2 events, so (F6)(a) applies. By (F4) and (F3) the entries are
(d_1+d_2-1) q_d - 8 a_d, (d_1+d_2-1) q_d' - 8 a_d' and off the diagonal -4 (b_d + b_d' + X_d).

### 2.4 Lines root:163, root:164, root:167 (inequalities) and root:161 (equation, no multiplier)

For every class d <= d' and each side: "B" with o = d and the vectors u = Bg, w = BCg, and "C" with o = d' and v = Cg, z = CBg. By the exchange rule it is enough to state side B. Let h = o_1 be the number of neighbours of i on this side.

    163 (h >= 2):   h q_o - [<u|T|u>]_o >= 0,                                      that is   (h-1) q_o - 8 a_o >= 0.
    164:            (10-h) [|w|^2]_o - [<w|T|w>]_o >= 0,                           that is   (9-h) C_o' - 8 [cbacbc]_o >= 0.
    167:            10 h q_o - 9 Q_o - 10 [<u|T|u>]_o + 9 t_d >= 0,                that is   10(h-1) q_o - 9 Q_o - 80 a_o + 9 t_d >= 0.
    161 (h = 1):    [<u|T|u>]_o = q_o,                                             that is   a_o = 0.

Proof. The short forms follow from <x|T|x> = |x|^2 + 8 Re<Ax|Cx> for x in the span of B (F4), with Ax = Au, Cx = z for x = u, and Aw = ABCg, Cw = CBCg.
163: u lies in the span of the h events of N_B, so T <= h there by (F6)(a). Explicitly the row is the average of sum_{y<y' in N_B} |conj(c_y') r_y - conj(c_y) r_y'|^2 with c_y = <g_y|g>, r_y = (2F-3)g_y.
164: w lies in the span of the 10-h events of B that are not neighbours of i, because <g_j|w> = 0 for j in N_B (F3). So T <= 10-h by (F6)(a).
167: <u|T|u> = <u|D|u> + 9 p_i, so the row is 10 [ (h - 9 sum_{y in N_B} p_y) |u|^2 - <u|D|u> ]_o, which is nonnegative by (F6)(b) for the set N_B.
161: for h = 1 the vector u is a multiple of one event, and <g_y|T|g_y> = 1.  QED

### 2.5 Line root:169 (48 equations: classes d <= d' and both sides, o = d or d')

    10 [<g|T AB|g>]_o - 9 t_d = 10 k_o + 10 q_o - 9 m_o,          that is     40 (a_o + b_o) = 10 k_o + 9 t_d - 9 m_o.

Proof. <g|D A B|g> = sum_{j in A} <g|D|g_j><g_j|u>. The term j = i is (1-9p_i)|u|^2, the others give k_o after complex conjugation. So [<g|DAB|g>]_o = k_o + q_o - (9/10) m_o. On the other hand
<g|DAB|g> = <g|TAB|g> - 9 p_i, and by (F5) <g|TAB|g> = <ATg|u> = <g+4A(z+w)|u> = |u|^2 + 4<z|Au> + 4<w|Au>.  QED      (Line 82 of edge_commutator.py is the same equation.)

### 2.6 Line root:176 (24 equations, one for each class d <= d')

    100 ( [<g|T|g>]_d + 4 [<g|T ABC|g>]_d + 4 [<g|T ACB|g>]_d ) - 810 t_d = 100 R_d + ( 100 r_d - 180 t_d + 81 e_d ).

Proof. Both sides are 100 [ |ADg|^2 ]_d. Right: |ADg|^2 = sum_{j in A} |<g_j|D|g>|^2, the term j = i is (1-9p_i)^2 = 1 - 18 p_i + 81 p_i^2, and the others give R_d. Left: by (F5) and D psi = 0
|ADg|^2 = <Dg|ADg> = <Dg|g> + 4<Dg|A(w+z)> = <g|T|g> + 4<g|T A(w+z)> - 9 p_i (1 + 4 + 4), since <Dg|y> = <g|T|y> - 9 s_i <psi|y> and <psi|Aw> = <psi|Az> = s_i; w = BCg and z = CBg.  QED
Written out with (F5) the equation is 100 R_d = 1600 ( [bcacb]_d + [cbabc]_d + 2 [bcabc]_d ) - 630 t_d - 81 e_d.

### 2.7 Line build:195 (29 equations)

For two reduced words W, W' the sums of [W]_d and [W']_d over all classes d are equal if the cyclic words aW and aW' differ by a rotation, a reversal and a permutation of the letters a, b, c.

Proof. 60 sum_d [W]_d = sum over the six orders of Re tr(AW), see 1.3. Rotation does not change a trace, reversal conjugates it (the projections are Hermitian), and permuting the letters permutes the six orders.  QED
The words that occur form 13 classes; the 29 rows compare each word with the first one of its class:
bac: bcb, cbc.   babc: bacb, bcbc, cabc.   babac: babcb, bacab, bcbcb, cabac, cacbc, cbcbc.   bacbc: bcacb, cbabc.   bababc: babacb, babcab, bcbcbc, cabcac, cacabc.
babcac: babcbc, bacacb, bacbcb, bcbcac, cababc, cabcbc.   bacabc: bacbac, bcabcb, bcacbc, bcbabc, cbacbc.   (The other classes give no row: "", b, bc, bab, and two of length 5 and 6 with one word up to symmetry.)

### 2.8 Line pairs:219 (24 Gram blocks, one for each class d <= d')

Put the events k of A other than i into classes G according to four data: min(2, number of common neighbours of i and k in B), the same for C, whether every neighbour of i in B is one of k, the same for C. Consider vectors in C^9 with
coordinates labelled by k in A, k not i:

    y_x = ( <g_k|x> )_k   for x = u, v, z, w,           y_G = ( 10 s_i s_k if k is in G, 0 otherwise )_k   for each class G.

Statement. The block is [ Gram matrix of y_u, y_v, y_z, y_w, y_G, ... ]_d, hence positive semidefinite.

Proof of the entries. <y_x|y_x'> = <x|A|x'> - conj<g|x> <g|x'>. The last term is |u|^4, |v|^4 and |u|^2|v|^2 for the pairs (u,u), (v,v), (u,v), which are the variables "diag"_d, "diag"_d', "diag_mix"_d, and zero if z or w occurs, since
<g|z> = <g|w> = 0. <y_x|y_G> = sum_{k in G} 10 Re <f_i|X|f_k> for x = Xg (X = B, C, CB, BC): 9 times the sum over the pair types in G of the pair variables 10 Re <f_k|B f_i>, 10 Re <f_k|C f_i>, 10 Re <C f_k|B f_i>, 10 Re <B f_k|C f_i>.
<y_G|y_G> = sum_{k in G} 100 p_i p_k is 9 times the sum of 2 "product". Different classes are disjoint, so <y_G|y_G'> = 0.  QED

## 3. The bound F <= 41/20 and other scalar facts

* F <= 41/20 on the orthogonal complement of psi: only block (ii) of 2.3. The inequality needed is (41/20)(1-|psi><psi|) - (F - 3|psi><psi|) >= 0 on the span of the thirty events, with this sign (an upper bound for F). It is tested on the
  seven vectors g, Bg, Cg, ABg, CBg, ACg, BCg. All 12 such blocks without leaves carry weight in the certificate noleaf, 19 of the 24 in the certificate leaf. The value matters: with F <= 41/20 + x the weighted sums would grow by at most
  (crude estimate, slack.py) a multiple of x that the certificates absorb for x <= 1.9e-4 (noleaf) and x <= 4.4e-4 (leaf). The largest value found numerically by the authors is 2.04904.
* The trace of D on a context is exactly 10 - 9 = 1. This needs exactly ten events per context, sum of p = 1 and <Yg_j|Zg_j> = 0 (no triangle). It is an identity, not an input. Used in 2.3 (iii)-(v).
* The trace of T on n orthonormal events is n, the trace of D is n - 9 sum p. Used in 2.3 (vi) and 2.4. Also identities.
* No other number enters: neither p <= 1/9, nor the bound for Q, nor a lower bound for F.
