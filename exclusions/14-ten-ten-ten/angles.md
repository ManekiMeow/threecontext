# Part "angles": overlaps through a third context, local Gram matrices, four-cycles, neighbourhood sums

Lines of coupled.py, pencil.py, fastcancel.py, adjacent_mass.py. B1, ..., B8 are the facts 1 to 8 of section 3 of ../14-ten-ten-ten.md.
Result: every line of the part is valid. No error found. What rests on trust is listed in section 7.

## 1. Notation

**Averages.** (A,B,C) runs through the six orders of the three contexts.
[h] = 1/60 times the sum of h(i) over the orders and the ten events i of A.
<h>_0 = 1/540 times the sum of h(i,j) over the orders and the ordered pairs of distinct events i, j of A.
<h>_1 = 1/600 times the sum of h(i,j) over the orders, i in A and j in B. Hence

    [sum over j in A, j != i, of h(i,j)] = 9 <h>_0,      [sum over j in B of h(i,j)] = 10 <h>_1.                      (W)

**Quantities of an event i of A.** g = f_i/sqrt(p_i) is the unit vector of the event with the phase for which <psi|g> = sqrt(p_i) > 0; p = p_i; t = 10 p.
N and N' are the sets of neighbours of i in B and in C; d = (|N|,|N'|) is its pair of degrees and d' = (|N'|,|N|) the reversed pair;
1_d is 1 if i has the degrees d and 0 otherwise.

    u = P_B g,   v = P_C g,   z = P_C P_B g,   w = P_B P_C g,       q = |u|^2,   q' = |v|^2,
    m = sum of t_j over N,   m' = sum of t_j over N',
    K = |P_A u|^2,   K' = |P_A v|^2,   U = Re <P_A u|P_A v>,   V = |z|^2,   V' = |w|^2,   X = Re <z|w>.

**Renaming (R).** [ ] contains all orders, so B and C may be exchanged:
[1_{d'} h(q,q',m,m',K,K',V,V',U,X,t)] = [1_d h(q',q,m',m,K',K,V',V,U,X,t)].

**The averages that occur.** r_d = [1_d], t_d = [1_d t], H_d = [1_d t^2], q_d = [1_d q], w_d = [1_d t q], y_d = [1_d t m], m_d = [1_d m],
G_d = [1_d q^2], J_d = [1_d q q'], C_d = [1_d V], X_d = [1_d X], M_d = [1_d m^2], L_d = [1_d m m'], a_d = [1_d m q], b_d = [1_d m' q].
By (R) the primed ones are the same numbers at d': [1_d q'] = q_{d'}, [1_d t q'] = w_{d'}, [1_d t m'] = y_{d'}, [1_d m'] = m_{d'}, [1_d q'^2] = G_{d'},
[1_d V'] = C_{d'}, [1_d m'^2] = M_{d'}, [1_d m' q'] = a_{d'}, [1_d m q'] = b_{d'}, and H, J, X, L are symmetric in d, d'.

**Types.** The type of an ordered pair (i,j) consists of the contexts (i, j in A: "same"; i in A, j in B: "cross"), adjacent or not, the degrees d_i, d_j and the numbers of common neighbours.
In the model r_d and t_d are sums over the types of same pairs with d_i = d (nine partners, weight 1/540, so the sum over the partners gives the weight 1/60);
q_d, w_d, y_d, m_d are ten times the sums over the types of adjacent cross pairs with d_i = d of <|<g_i|g_j>|^2>_1, <t_i |<g_i|g_j>|^2>_1, <t_i t_j>_1, <t_j>_1.
A variable for a pair stands for all types that arise from each other by exchanging i and j or the names B and C; these averages are equal, because the average contains all orders and ordered pairs.
All sums over types below are complete: the types with variables in the model are exactly the types allowed by B2, B4, B6, B7 (13,406 types, own enumeration, typelist.py).

## 2. Facts used in the proofs

(T) *No triangle.* An event of N and an event of N' are never adjacent, hence orthogonal. So the events of N and N' together form an orthonormal family,
u = sum over j in N of g_j <g_j|g>, v = the same sum over N', u is orthogonal to v, <g|u> = q, <g|v> = q', and |g - u - v|^2 = 1 - q - q' >= 0.

(S) *State.* psi lies in every context, so P_X psi = psi and <psi|P_X x> = <psi|x>. Therefore psi has the same product sqrt(p) with g, u, v, z, w.
Also F psi = 3 psi.

(N) *Common neighbours.* <g_j|P_X|g_i> = sum over y in X of <g_j|g_y><g_y|g_i> contains only common neighbours y of i and j. If i and j are adjacent there is none (no triangle), and the number is 0.

(D) *Deficits.* In a context the ten numbers 1 - 9 p_j are nonnegative (B1) and have the sum 10 - 9 = 1. So for k events N of one context the sum of 1 - 9 p_j over N lies between 0 and 1:

    10(k-1) <= 9 (sum of t_j over N) <= 10 k,        in particular p_i + p_j >= 1/9 for two events of a context.

(P) *Positivity.* For vectors x_1,...,x_n and a number c >= 0 the matrix c Re <x_a|x_b> is positive semidefinite, since its value at a real vector s is c |sum s_a x_a|^2. Averages of such matrices are positive semidefinite.

(C) *Caps.* t_i <= c(d_i) with the table

    (2,2) 25/27   (2,3) 40/39   (2,4) 28/27   (2,5) 40/39   (2,6) 25/27   (2,7) 20/27   (2,8) 14/27   (3,5) 200/189   (3,6) 25/27   (3,7) 2/3
    (4,5) 40/39   (4,6) 50/69   (5,5) 20/27   (1,b) 2/5 for b <= 8   (1,9) 80/297   all others 10/9     (symmetric in the two degrees).

Proof. By (T) and (S) the vectors x_1 = sum of f_j over N, x_2 = sum of f_j over N', x_3 = psi - x_1 - x_2 are orthogonal, have the squared norms x = m/10, y = m'/10, 1-x-y and the products sqrt(p), sqrt(p), -sqrt(p) with g.
Bessel gives p (1/x + 1/y + 1/(1-x-y)) <= 1 (B5), and (D) gives (a-1)/9 <= x <= a/9, (b-1)/9 <= y <= b/9. The function h(x,y,z) = 1/(1/x+1/y+1/z) is concave and homogeneous,
so h(x,y,z) <= h0^2 (x/x0^2 + y/y0^2 + z/z0^2) for any positive point (x0,y0,z0) with h0 = h(x0,y0,z0). The right side is linear; its largest value over the polygon of admissible (x,y,1-x-y) is attained at a vertex.
With the point where h is largest this gives the table (caps.py, exact fractions). For (1,b), b <= 8, use B4: p <= 1/25.

## 3. coupled.py

**E 115** (88 rows). For each of the 44 pairs d, with sums over the types T of non-adjacent pairs with d_i = d,

    10 t_d - H_d = 9 sum_T <1_T t_i t_j>_0,          10 t_d - y_d = 10 sum_T <1_T t_i t_j>_1.

Proof. The t_j of a context have the sum 10. So t_i (10 - t_i) is the sum of t_i t_j over the other events j of A, and t_i (10 - m) is the sum over the events j of B that are not neighbours of i. Multiply by 1_d, average, use (W).

**E 117** (4 rows). Put Q = sum of |<g_i|g_j>|^2 over all ordered pairs of events of different contexts, k = sum of tr(P_X P_Y P_X P_Y) over the six ordered pairs of contexts, D = k - Q/2 + 3/8 (definition of the variable D),
C = sum over the orders and i in A of |P_C P_B g_i|^2. For a pair d put

    K_d = G_d + 9 sum_T <1_T |<g_j|P_B|g_i>|^2>_0,       U_d = J_d + 9 sum_T <1_T Re( conj<g_j|P_B|g_i> <g_j|P_C|g_i> )>_0       (T: same pairs with d_i = d),
    V_d = 10 sum_T <1_T |<g_j|P_C|g_i>|^2>_1                                                                                    (T: non-adjacent cross pairs with d_i = d').

The rows are Q = 60 sum_d q_d,   8 D = 480 sum_d K_d - 4 Q + 3,   C = 60 sum_d U_d,   C = 60 sum_d V_d.

Proof. The coordinates of P_A u in the basis g_j (j in A) are <g_j|P_B|g_i>; the coordinate j = i is q. In the same way for P_A v with P_C and q'. Hence K = q^2 + sum over j != i of |<g_j|P_B|g_i>|^2, U = q q' + sum over j != i of Re(...),
and by (W) K_d = [1_d K], U_d = [1_d U]. Now 60 times the sum over d removes the indicator and gives the sum over orders and i in A:

    of |P_B g_i|^2: Q, since every ordered pair of contexts begins exactly one order;       of K: sum over orders of tr(P_A P_B P_A P_B) = k;
    of U: sum over orders of Re tr(P_A P_B P_A P_C) = sum over orders of tr(P_B P_A P_C P_A) = sum over orders and j in B of |P_C P_A g_j|^2, which is C after exchanging the names A and B.

The coordinates of w = P_B P_C g_i in the basis g_j (j in B) are <g_j|P_C|g_i>. For neighbours j of i they vanish by (N). Hence V' is the sum of |<g_j|P_C|g_i>|^2 over the j in B not adjacent to i, and V_d = [1_{d'} V'] = [1_d V] = C_d by (R). The sum over d is C/60.

**E 133** (24 rows, d <= d') and **E 135** (20 rows, d > d'): V_d = C_d. This was just proved.

(Line 132, U_d - U_{d'}, is not in the list of the part. Its 20 rows have no nonzero coefficient, so it is empty and harmless.)

**G 57** (24 blocks, d <= d'). The matrix

    [ r_d     t_d     q_d      q_{d'}  ]
    [ t_d     H_d     w_d      w_{d'}  ]
    [ q_d     w_d     G_d      J_d     ]
    [ q_{d'}  w_{d'}  J_d      G_{d'}  ]    =  [1_d x x^T]   with the real vector x = (1, t, q, q').

**I 65** (72 rows). J_d >= 0,  q_d - G_d - J_d >= 0,  q_{d'} - G_{d'} - J_d >= 0.
Proof. They are [1_d q q'], [1_d q (1-q-q')], [1_d q' (1-q-q')], and 1-q-q' = |g-u-v|^2 by (T).

**I 96** (12,864 = 3 x 4,288 rows). For every type T of non-adjacent pairs with d_i = d, d_j = e and caps c(d) = a/b, c(e) = c/h

    <1_T (a - b t_i)(c - h t_j)> >= 0,     <1_T t_j (a - b t_i)> >= 0,     <1_T t_i (c - h t_j)> >= 0       (same pairs < >_0, cross pairs < >_1).

Proof. All factors are nonnegative by (C). Expanded, the first is a c r_T - a h <t_j> - b c <t_i> + b h <t_i t_j>.

**G 108** (4,000 blocks) and **I 110** (288 rows). For a type T of non-adjacent pairs let beta_X = <g_j|P_X|g_i>. For same pairs take x = (sqrt(t_i t_j), beta_B, beta_C), for cross pairs x = (sqrt(t_i t_j), beta_C).
Leave out beta_X if the type has no common neighbour in X; then beta_X = 0 by (N). The block is <1_T Re(conj(x_a) x_b)>, with the entries <t_i t_j>, 10 Re <f_j|P_X|f_i>, |beta_X|^2 and Re(conj(beta_B) beta_C).
Proof. (P) for the numbers x_a (vectors of the complex line), and sqrt(t_i t_j) beta_X = 10 <f_j|P_X|f_i>. If the type has no common neighbours, the block is the single number <1_T t_i t_j> >= 0: line 110.

**I 112** (3,163 rows, X the first context of the type: B for same pairs, C for cross pairs) and **I 114** (1,591 rows, same pairs, X = C). <1_T (1 - 4 |<g_j|P_X|g_i>|^2)> >= 0.
Proof. i and j are different events of a context or non-adjacent, so g_i and g_j are orthogonal. The reflection R = 2 P_X - 1 is unitary and <g_j|R|g_i> = 2 beta_X. So 1 - 4|beta_X|^2 = |R g_i|^2 - |<g_j|R g_i>|^2 = |R g_i - g_j <g_j|R g_i>|^2 >= 0.
(In 114 the row is left out when it would repeat 112.)

**G 143** (24 blocks, d <= d'). The matrix

    [ q_d - K_d      - U_d            ]
    [ - U_d          q_{d'} - K_{d'}  ]   =  [1_d Re Gram( (1-P_A) u, (1-P_A) v )].

Proof. |(1-P_A)u|^2 = q - K, |(1-P_A)v|^2 = q' - K', and <(1-P_A)u|(1-P_A)v> = <u|v> - <P_A u|P_A v> with <u|v> = 0 by (T). [1_d K'] = K_{d'} by (R).

**G 145** (24 blocks, d <= d'). For x = (g, u, v) the block is 200 [1_d Re <x_a| (21/10)(1 - psi psi*) + 3 psi psi* - F |x_b>], explicitly 420 S + 18 t_d (1 1 1)^T(1 1 1) - 200 R with

    S = [ r_d    q_d    q_{d'} ]        R = [ r_d + q_d + q_{d'}    2 q_d                2 q_{d'}                      ]
        [ q_d    q_d    0      ]            [ 2 q_d                 q_d + K_d + V_d      U_d                           ]
        [ q_{d'} 0      q_{d'} ]            [ 2 q_{d'}              U_d                  q_{d'} + K_{d'} + V_{d'}      ].

Proof. S is the average of the Gram matrix of g, u, v by (T). Each of the three vectors has the product sqrt(p) with psi by (S), so the part of psi contributes p = t/10 to every entry: 200 (3 - 21/10) t/10 = 18 t. For F = P_A + P_B + P_C:
<g|F|g> = 1+q+q'; <u|F|g> = <u|P_A g> + <u|P_B g> + <u|P_C g> = q + q + 0; <u|F|u> = K + q + V; <v|F|v> = K' + V' + q'; <u|F|v> = <P_A u|P_A v> + <u|v> + <u|v> = <P_A u|P_A v>.
F leaves the orthogonal complement of psi invariant and F <= 41/20 <= 21/10 there (B8), so the operator is positive. Use (P).

**I Q 159** (1 row). 81 - 4 Q >= 0, where Q is the sum of |<g_i|g_j>|^2 over all ordered pairs of events of different contexts (the variable is Q/32, the row is 81 - 128 Q/32). This is exactly the bound Q <= 81/4 of B8.

## 4. pencil.py

**E 102** (2 rows). C = 60 sum_d C_d and Y = 30 sum_d X_d, where Y = 32 times the variable "fifth" is defined as half the sum of X = Re <z|w> over the orders and i in A.
Proof. 60 sum_d [1_d h] is the sum of h over the orders and i in A. (The row collects d and d' : 60 (C_d + C_{d'}) or 60 C_d if d = d'; 60 X_d or 30 X_d if d = d', since X_d = X_{d'}.)

**G 91** and **G 90** (24 blocks each, d <= d'). Let x = (u, v, g-u-v, z, w, sqrt(10 t) psi). The real part of its Gram matrix is

    E(t; q,q',V,V',X) =
    [ q     0     0          V    0    t   ]
    [ 0     q'    0          0    V'   t   ]
    [ 0     0     1-q-q'    -V   -V'  -t   ]
    [ V     0    -V          V    X    t   ]
    [ 0     V'   -V'         X    V'   t   ]
    [ t     t    -t          t    t    10t ].

Line 91 is [1_d t E], line 90 is [1_d (a - b t) E] with the cap c(d) = a/b. Both are positive semidefinite by (P), since t >= 0 and a - b t >= 0 by (C).
In the variables: [1_d t q] = w_d, [1_d t q'] = w_{d'}, and [1_d t V], [1_d t V'], [1_d t X] are the averages 10 |P_C P_B f_i|^2, 10 |P_B P_C f_i|^2, 10 Re <P_C P_B f_i|P_B P_C f_i>.
Proof of the entries. <u|z> = <u|P_C u> = V. <u|w> = <P_B u|v> = <u|v> = 0 and <v|z> = <P_C v|u> = <v|u> = 0. <v|w> = V'. <g|z> = <P_C g|u> = <v|u> = 0 and in the same way <g|w> = 0, so g-u-v has the products -V and -V' with z and w.
g-u-v is orthogonal to u and v by (T) and has the squared norm 1-q-q'. The products with psi are sqrt(p), sqrt(p), sqrt(p) - 2 sqrt(p) = -sqrt(p), sqrt(p), sqrt(p) by (S), and sqrt(10 t) sqrt(p) = t.

**G 94** (44 blocks, one for every d). With the cap c(d) = a/b

    b [1_d Re Gram( z, t z, sqrt(10 t)(psi - sum of f_y over N') )] + [1_d t (a - b t) V] e_2 e_2^T
      = [ b C_d          b [1_d t V]     b t_d                    ]
        [ b [1_d t V]    a [1_d t V]     b H_d                    ]
        [ b t_d          b H_d           b (10 t_d - y_{d'})      ].

Proof. z = P_C u has the coordinate <g_y|P_B|g_i> at y in C, which vanishes for y in N' by (N). So z is orthogonal to every f_y with y in N', and its product with the third vector is sqrt(10 t) sqrt(p) = t. The squared norm of the third vector is 10 t (1 - m'/10) = 10 t - t m'.
The second summand is nonnegative by (C) and turns b t^2 V into a t V.

## 5. fastcancel.py, line 55 (28 rows)

**Classes.** An event i of A gets one of five classes from its degrees (x,y), x towards the context B of the middle events: 0: x <= 2; 1: x > 2, y <= 2; 2: (3,3); 3: x = 3, y > 3; 4: the rest.

**Statement.** Let i, j be different events of A, T the set of their common neighbours in B, x_y = <g_y|g_i>, s_y = <g_y|g_j> for y in T, P_T the projection onto the span of the g_y, y in T, and

    Z = sum over y in T of |x_y s_y|^2,       Y = |sum over y in T of conj(x_y) s_y|^2 = |<g_i|P_B|g_j>|^2.

Then for both signs        2 (Z - Y) <= 9 |P_T(f_i +- f_j)|^2.                                                       (1)

The row for the classes a <= b and a sign is 90 times the average < >_0 of the difference of the two sides over the pairs with at least two common neighbours, i of class a and j of class b.

Proof of (1). Let G be the matrix with the rows (|x|^2, <x|s>), (<s|x>, |s|^2) (sums over T). It is the compression of the projection P_T to the orthonormal pair g_i, g_j, so its eigenvalues satisfy 0 <= l1 <= l2 <= 1 and det G = l1 l2 <= l1.
The smallest eigenvalue is at most the value of G at the unit vector (sqrt(p_i), +- sqrt(p_j))/sqrt(p_i+p_j), which is |P_T(f_i +- f_j)|^2/(p_i+p_j) <= 9 |P_T(f_i +- f_j)|^2 by (D). Finally by expansion

    det G - 2 (Z - Y) = sum over pairs y < y' in T of |x_y s_y' + x_y' s_y|^2 >= 0.

The same as a sum of nonnegative terms, with W = |P_T(f_i +- f_j)|^2:

    9 W - 2(Z-Y) = (9 - 1/(p_i+p_j)) W + ( W/(p_i+p_j) - l1 ) + l1 (1 - l2) + sum over y < y' of |x_y s_y' + x_y' s_y|^2.

Proof of the row. In the variables the row is 81 (E_ab + E_ba +- 2 P_ab) - 10 (2 S_ab - 18 Y_ab) >= 0. Here E_ab, P_ab are the averages < >_0 of 10 |P_T f_i|^2 and 10 Re <P_T f_i|P_T f_j> over the pairs of classes (a,b) with |T| >= 2. By the exchange of i and j

    E_ab + E_ba +- 2 P_ab = < 10 |P_T(f_i +- f_j)|^2 >_0      (also for a = b, where both sides run over ordered pairs).

Y_ab is the average < >_0 of Y over all pairs of classes (a,b) with |T| >= 1. S_ab is the average over the middle event y (in the first context, ends in the second one) of s_a(y) s_b(y), minus, if a = b, the sum of |<g_y|g_i>|^4 over the ends i of class a,
where s_a(y) is the sum of |<g_y|g_i>|^2 over the neighbours i of y of class a in one other context. This counts exactly the ordered pairs i != j of ends of classes a, b with the common neighbour y, so S_ab = [sum over j != i of Z] = 9 <Z>_0.
Hence 10 (2 S_ab - 18 Y_ab) = 180 <Z - Y>_0, and pairs with |T| = 1 may be dropped, because Z = Y for them. The row is < 810 W - 180 (Z - Y) >_0 = 90 < 9 W - 2 (Z-Y) >_0.

There are 14 pairs of classes with two signs. The pair (0,0) has no row: two events with at most two neighbours in B and two common ones would have the same neighbours, against B2.
The constant 9 is the best possible: T of two events, x = (1,1)/sqrt 2, s = (1,-1)/sqrt 2, p_i + p_j = 1/9 gives equality in (1).

## 6. adjacent_mass.py

**E 38** (2 rows). With n the number of common neighbours of the type, and |N| the first entry of d,

    9 sum over types of same pairs of n_B <t_i t_j>_0 + sum_d |N| H_d = sum_d M_d,             10 sum over types of non-adjacent cross pairs of n_C <t_i t_j>_1 = sum_d L_d.

Proof. For an event y of B the square of the sum of t_i over its neighbours i in A is the sum of t_i t_j over all ordered pairs of neighbours, i = j included. Sum over y: the sum over ordered pairs i, j in A of t_i t_j times the number of common neighbours in B, where i = j has |N_i|.
Average over the orders: the left side becomes [m^2] (rename so that y is the event of the first context), the right side is 9 <n_B t_i t_j>_0 + [ |N| t^2 ].
In the same way, for y in C the product of the sums of t over its neighbours in A and in B is the sum of t_i t_j over i in A, j in B with the common neighbour y; adjacent pairs have none. The average of the product is [m m'].

**G 61** (24 blocks, d <= d'). [1_d x x^T] with x = (1, t, m, m', q, q'):

    [ r_d     t_d     m_d      m_{d'}   q_d     q_{d'}  ]
    [ t_d     H_d     y_d      y_{d'}   w_d     w_{d'}  ]
    [ m_d     y_d     M_d      L_d      a_d     b_{d'}  ]
    [ m_{d'}  y_{d'}  L_d      M_{d'}   b_d     a_{d'}  ]
    [ q_d     w_d     a_d      b_d      G_d     J_d     ]
    [ q_{d'}  w_{d'}  b_{d'}   a_{d'}   J_d     G_{d'}  ].

**I 62** (72 rows, d <= d').

    a_d - t_d >= 0,     a_{d'} - t_d >= 0,     10 (r_d - q_d - q_{d'}) - m_d - m_{d'} + a_d + b_d + b_{d'} + a_{d'} - t_d >= 0.

Proof. They are the averages of m q - t, m' q' - t and (1-q-q')(10-m-m') - t. Cauchy-Schwarz for u and x_1 = sum of f_j over N: <x_1|u> = <x_1|g> = sqrt(p), |x_1|^2 = m/10, so p <= q m/10. In the same way for N'.
Cauchy-Schwarz for g-u-v and x_3 = psi - x_1 - x_2: the product is sqrt(p) - 2 sqrt(p) = -sqrt(p), and |x_3|^2 = 1 - (m+m')/10, so p <= (1-q-q')(10-m-m')/10.
As a sum of squares: m q - t = 10 times the sum over pairs j < l in N of | sqrt(p_j) <g_l|g> - sqrt(p_l) <g_j|g> |^2.

**I 72** (44 rows). With k = |N| the first entry of d: 90 (2k-1) m_d - 81 M_d - 100 k (k-1) r_d >= 0.
Proof. It is [1_d (10k - 9m)(9m - 10(k-1))], and both factors are nonnegative by (D).

**I 76** (264 = 44 x 6 rows). For each of the weights R = q, q', 1-q-q': 10 k [1_d R] - 9 [1_d m R] >= 0 and 9 [1_d m R] - 10 (k-1) [1_d R] >= 0.
Proof. They are [1_d R (10k - 9m)] and [1_d R (9m - 10(k-1))]; use (T) and (D). In the variables [1_d m q] = a_d, [1_d m q'] = b_{d'}, [1_d m (1-q-q')] = m_d - a_d - b_{d'}.

**I 78** (48 rows, d <= d'). With d = (h,l)

    100 h l r_d - 90 l m_d - 90 h m_{d'} + 81 L_d >= 0,          90 l m_d + 90 (h-1) m_{d'} - 81 L_d - 100 (h-1) l r_d >= 0.

Proof. They are [1_d (10h - 9m)(10l - 9m')] and [1_d (9m - 10(h-1))(10l - 9m')]; use (D).

## 7. How it was confirmed

NUMBERS

