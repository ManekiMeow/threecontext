# Part "energies": squared overlaps, second moments of the probabilities, fourth-order traces

Lines of d19.py (8), variance19.py (4), curvature.py (6), pair_charge.py (3).

**Result.** All 21 lines are valid. No error was found. Section 2 has the five lemmas, section 3 one statement with proof per line,
section 4 the confirmation, section 5 the special cases and the rows that no test reaches, section 6 what is taken over from other parts.

Input facts used (numbers as in section 3 of ../14-ten-ten-ten.md): 1 (p <= 1/9), 4 and 5 (caps on p by degree). Facts 2, 6, 7 enter only through the
list of pair types: every pair type that occurs in a realization has to be in the model, otherwise the sums over partners are incomplete.
Fact 8 (Q <= 81/4, F <= 41/20) is not used by any line of this part.

## 1. Notation

**Vectors.** The thirty events are unit vectors g_i with the phase <g_i|psi> = sqrt(p_i) > 0, so f_i = sqrt(p_i) g_i. G_ij = <g_i|g_j>, t_i = 10 p_i,
delta_i = 1 - 9 p_i. By fact 1, delta_i >= 0 and t_i <= 10/9. In every context the ten p_i sum to 1, so the ten t_i sum to 10 and
the ten delta_i sum to 1.

**Orders.** (X,Y,Z) runs over the six orders of the three contexts. For i in X, N_Y(i) and N_Z(i) are the sets of neighbours and
d(i) = (k,l) = (|N_Y(i)|, |N_Z(i)|). d' = (l,k) is the reversed pair. For j in Y, d(j) = (neighbours in X, neighbours in Z).

**Averages.**

    E_d[phi]     = 1/60  sum over the orders and over i in X with d(i) = d,                     of phi(i)
    [phi]_{d,h}  = 1/600 sum over the orders, i in X, j in Y adjacent, d(i) = d, d(j) = h,      of phi(i,j)
    [phi]_tau    = 1/540 sum over the orders, i != j in X of the type tau = (d,e;n,m),          of phi(i,j)

Type tau = (d,e;n,m) means d(i) = d, d(j) = e (both with respect to the same order (Y,Z)), n common neighbours in Y and m in Z.
Three rules follow at once.

    (A1) 10 sum_h [phi]_{d,h} = E_d[ sum over j in N_Y(i) of phi(i,j) ],     9 sum_{tau with first degree d} [phi]_tau = E_d[ sum over j in X, j != i ].
    (A2) Renaming Y <-> Z:  E_{d'}[phi] = E_d[phi with Y and Z exchanged].  For d = (k,k) the two averages agree.
    (A3) Renaming the pair: [phi(i,j)]_{d,h} = [phi(j,i)]_{h,d}, [phi(i,j)]_{(d,e;n,m)} = [phi(j,i)]_{(e,d;n,m)}.

All averages have nonnegative weights. The real part of a complex Gram matrix is positive semidefinite, and an average of positive semidefinite
matrices is positive semidefinite. So for a Gram block it suffices to give vectors for one fixed order and one fixed root or pair, and
for an inequality a nonnegative number for one fixed order and one fixed root or pair.

**Local quantities.** For fixed (X,Y,Z) and i in X

    u = P_Y g_i,  v = P_Z g_i,  z = P_Z u,  w = P_Y v,  U = (1-P_X) u,  V = (1-P_X) v,
    q_Y = |u|^2,  q_Z = |v|^2,  x = sum of p_j over N_Y(i),  y = sum of p_j over N_Z(i),  m_Y = 10 x,  m_Z = 10 y,
    s = sum of f_j over N_Y(i),  s' = sum of f_j over N_Z(i),  rho = g_i - u - v,  sigma = psi - s - s'.

**Variables of the model that occur here,** as defined by evalmodel.py.

    pair type (d,h) of an edge:  'r' = [1], 0: [t_i], 1: [t_j], 'x' = [10 Re<f_i|f_j>] = [sqrt(t_i t_j) Re G_ij], energy = [t_i |G_ij|^2]
    d19 square = [|G_ij|^2]_{d,h},  half_product = [t_i t_j]_{d,h}/2 (one variable for (d,h) and (h,d), by A3),  half_second = E_d[t_i^2]/2 (one for d and d', by A2)
    pair type tau in a context:  'r' = [1], 0: [t_i], 1: [t_j], four product = [t_i t_j]/2,
        cross = [10 Re<f_j|P_Y f_i>] and the same with Z,
        entry = [10 Re<P_Y f_i|P_Z f_j>]:  only neighbours of i alone in Y and of j alone in Z contribute, all other pairs of neighbours are orthogonal
        norm = [|<g_j|P_Y|g_i>|^2] and the same with Z,  mix = [Re conj<g_j|P_Y|g_i> <g_j|P_Z|g_i>],
        path_norm = [|H_ji|^2],  path_mix = [Re conj<g_j|P_Y|g_i> H_ji] and the same with Z,   where H_ji = 4<g_j|P_Y P_Z + P_Z P_Y|g_i> - 9 sqrt(p_i p_j)
    edge_comm(d,h;a,b) = 10 [Re conj(c_a) c_b]_{d,h},   c = (G_ji, sqrt(p_i p_j), <g_j|U>, <g_j|V>, <g_j|z>)
    nonedge_comm(d;a,b) = E_d[ sum over j in Y outside N_Y(i) of Re conj(c_a) c_b ],  a,b in {2,3,4}
    C(d) = E_d|z|^2,  X(d) = E_d Re<z|w>,  comm_uz(d) = E_d Re<P_X u|z>,  comm_uw(d) = E_d Re<P_X u|w>,  qm(d,1) = E_d[m_Y q_Y]/8,  qm(d,0) = E_d[m_Z q_Y]/8
    sum Q, D, C = Q/32, D/32, C/32  and  fifth = X5/32  with the traces of Lemma 4.

By (A1) the model expresses, for every class d,

    R = E_d[1],  T = E_d[t_i],  H2 = E_d[t_i^2],  Q_Y = E_d[q_Y],  W_Y = E_d[t_i q_Y],  M_Y = E_d[m_Y],  TM_Y = E_d[t_i m_Y]

(for example Q_Y = 10 sum_h [|G_ij|^2]_{d,h}, since q_Y = sum of |G_ij|^2 over N_Y(i)), and by (A2) the same sums for d' are Q_Z, W_Z, M_Z, TM_Z of the class d.

## 2. Lemmas

**Lemma 1 (neighbours).** Let i be in X and d(i) = (k,l).
(a) The vectors g_j, j in N_Y(i) or N_Z(i), are orthonormal. u and v are the projections of g_i onto the spans of the two sets, u is orthogonal to v, s to s'.
    rho and sigma are orthogonal to all these g_j, |rho|^2 = 1 - q_Y - q_Z >= 0 and |sigma|^2 = 1 - x - y >= 0.
(b) <u|s> = <v|s'> = sqrt(p_i) and <rho|sigma> = -sqrt(p_i).   (c) <psi|u> = <psi|v> = sqrt(p_i), <psi|rho> = -sqrt(p_i).
(d) p_i <= q_Y x,  p_i <= q_Z y,  p_i <= (1-q_Y-q_Z)(1-x-y).
(e) (k-1)/9 <= x <= k/9,  (l-1)/9 <= y <= l/9,  1-x-y <= (11-k-l)/9.

Proof. (a) Events of one context are orthogonal. An event of N_Y(i) and one of N_Z(i) are not adjacent, otherwise they form a triangle with i. Events
of Y outside N_Y(i) are orthogonal to g_i, so u = sum of g_j <g_j|g_i> over N_Y(i). Since f_j = g_j <g_j|psi>, s + s' is the projection of psi onto the span of all these g_j.
(b) s lies in the span of Y and the other f_j of Y are orthogonal to g_i: <u|s> = <g_i|s> = <g_i|sum of all f_j of Y> = <g_i|psi>. Further <rho|sigma> = <g_i|sigma> = sqrt(p_i)(1-1-1).
(c) P_Y psi = psi. (d) Cauchy-Schwarz in (b). (e) By fact 1 the 10-k other events of Y have total probability at most (10-k)/9. []

**Lemma 2 (the operators S and H).** Let F = P_X+P_Y+P_Z, S = 2F - 3 - 3 psi psi*, H = S^2. S is Hermitian, S psi = 0, and H = 4F^2 - 12F + 9 - 9 psi psi*.
(a) P_X H P_X = P_X + 4 P_X (P_Y P_Z + P_Z P_Y) P_X - 9 psi psi*.
(b) <g_i|H|g_i> = |S g_i|^2 = delta_i for every event.
(c) For i != j in X:  <g_j|H|g_i> = 4<g_j|P_Y P_Z + P_Z P_Y|g_i> - 9 sqrt(p_i p_j) = H_ji.
(d) For an edge i in X, j in Y:  <g_j|H|g_i> = G_ji - 9 sqrt(p_i p_j) - 4<g_j|U> - 4<g_j|V> + 4<g_j|z>.
(e) |<g_j|H|g_i>|^2 <= delta_i delta_j for all i, j.

Proof. F psi = 3 psi gives S psi = 0 and the formula for H. (a) P_X F P_X = P_X + P_X P_Y P_X + P_X P_Z P_X, and expanding (P_X + P_X P_Y + P_X P_Z)(P_X + P_Y P_X + P_Z P_X)
gives P_X F^2 P_X = P_X + 3 P_X P_Y P_X + 3 P_X P_Z P_X + P_X(P_Y P_Z + P_Z P_Y)P_X. The terms with one projection between cancel (4*3 = 12) and 4-12+9 = 1.
(b) By (a), since <g_i|P_Y P_Z|g_i> = <u|v> = 0. (c) By (a) and <g_j|g_i> = 0.
(d) i and j have no common neighbour, so <g_j|P_Z|g_i> = 0 and <g_j|F|g_i> = 2 G_ji. F g_i = g_i + u + v. With P_Y g_j = g_j and <g_j|u> = G_ji, <g_j|v> = 0:
<g_j|F|u> = (G_ji - <g_j|U>) + G_ji + <g_j|z>, <g_j|F|v> = -<g_j|V>. So <g_j|F^2|g_i> = 4 G_ji - <g_j|U> - <g_j|V> + <g_j|z>, and 16 - 24 + 9 = 1.
(e) <g_j|H|g_i> = <S g_j|S g_i>, Cauchy-Schwarz and (b). []

**Lemma 3 (ordered paths).** For i != j in X:   16 - 90 (p_i+p_j) + 540 Re<P_Y f_i|P_Z f_j> >= 0.

Proof. Put
    Y1 = (1408009/3984) psi + 712 (f_i+f_j) - 1547 (P_Y f_i + P_Z f_j) - 1157 (P_Z f_i + P_Y f_j),
    Y2 = 445 (f_i-f_j) - 533 (P_Y f_i - P_Z f_j) - 1157 (P_Z f_i - P_Y f_j).
Then
    (9/70304) (|Y1|^2 + |Y2|^2) = c0 - 90 (p_i+p_j) + 540 Re<P_Y f_i|P_Z f_j>,      c0 = (9/70304)(1408009/3984)^2 = 15.98949... < 16.
To check the identity use <psi|f_i> = <psi|P_Y f_i> = <psi|P_Z f_i> = |f_i|^2 = p_i, <f_i|P f_i> = |P f_i|^2, <f_i|f_j> = 0, <P_Y f_i|P_Z f_i> = 0 (Lemma 1a),
and <f_i|P f_j> = <P f_i|f_j> = <P f_i|P f_j>, also with j in place of i. The coefficients in |Y1|^2+|Y2|^2 are
    p_i:              712^2 + 445^2 + 2(1408009/3984)(712-1547-1157) = 704969 - 1408009 = -703040 = -90 * 70304/9
    |P_Y f_i|^2:      1547^2 + 533^2 - 2(712*1547 + 445*533) = 2677298 - 2677298 = 0
    |P_Z f_i|^2:      2*1157^2 - 2*1157*(712+445) = 0
    2 Re<f_i|P f_j>:  1157 (1547 - 533 - 712 + 445) - 712*1547 + 445*533 = 864279 - 864279 = 0   (P = P_Y and P = P_Z)
    Re<P_Y f_i|P_Z f_j>:  2 (1547^2 - 533^2) = 4218240 = 540 * 70304/9
    Re<P_Z f_i|P_Y f_j>:  2 (1157^2 - 1157^2) = 0
and by the symmetry i <-> j, Y <-> Z the remaining ones are the same. []
(The constant 16 is almost sharp for this argument: the semidefinite program has the optimum 15.98949.)

**Lemma 4 (traces).** Let the sums run over ordered pairs X != Y, over all six orders (X,Y,Z), or over the three contexts X with {Y,Z} the two others:
    Q = sum tr P_X P_Y,  K = sum tr (P_X P_Y)^2,  D = K - Q/2 + 3/8,  C = sum over (X,Y,Z) of tr P_X P_Y P_Z P_Y,  X5 = sum over X of Re tr P_X (P_Y P_Z)^2.
(a) sum over X != Y of Re tr(P_X P_Y P_X H) = Q + 16 X5 - 54.
(b) tr(F H^2) = 160 X5 - 16 (D + 2C) + 8 Q - 207.

Proof. In both cases tr P_X P_Y P_Z = sum of G_ij G_jk G_ki = 0, because there is no triangle.
(a) By Lemma 2(a), tr(P_X P_Y P_X H) = tr P_X P_Y + 4 tr P_X P_Y P_X P_Y P_Z + 4 tr P_X P_Y P_X P_Z P_Y - 9. The two traces of length five are tr P_Z (P_X P_Y)^2 and its conjugate
(cyclic rotation), so the real part is tr P_X P_Y + 8 Re tr P_Z (P_X P_Y)^2 - 9. Summing over the six ordered pairs counts every Z twice.
(b) Expand tr F^n in the 3^n words and reduce each word cyclically with P^2 = P. The shapes and their numbers are

    n   constant   P_X P_Y   P_X P_Y P_Z   (P_X P_Y)^2   P_X P_Y P_X P_Z   P_X P_Y P_X P_Y P_Z     tr F^n
    2       3          6           -              -                -                  -             30 + Q
    3       3         18           6              -                -                  -             30 + 3Q
    4       3         36          24              6               12                  -             30 + 6Q + K + 2C
    5       3         60          60             30               60                 30             30 + 10Q + 5K + 10C + 10 X5

Every shape is evenly distributed over its representatives: three unordered pairs with sum of traces Q/2 (respectively K/2), three choices of the letter that occurs twice in
P_X P_Y P_X P_Z with sum C/2, three choices of the single letter in the last shape with sum X5 (half of the words give the conjugate trace).
Off psi, H^2 = 16 (F-3/2)^4, and H psi = 0. Hence tr F H^2 = 16 tr F(F-3/2)^4 - 16*3*(3/2)^4 = 16 tr F^5 - 96 tr F^4 + 216 tr F^3 - 216 tr F^2 + 81*30 - 243
= -213 + 16 Q - 16 K - 32 C + 160 X5. Insert K = D + Q/2 - 3/8. []

**Lemma 5 (caps).** For every class d there is a rational c(d) = a/b with t_i <= c(d) for all events of the class d (facts 1, 4, 5; the table is `cap` in elem.py). If d(i) = (2,l), 2 <= l <= 5, and j is in N_Y(i), then
    t_i <= c(2,l) - kappa_l (10/9 - t_j),     kappa_2 = 7/48, kappa_3 = 27/169, kappa_4 = 11/75, kappa_5 = 20/169.

Proof. The first part is fact 5: Bessel's inequality for g_i and the orthogonal vectors s, s', sigma with the inner products sqrt(p_i), sqrt(p_i), -sqrt(p_i) of Lemma 1 gives
p_i <= phi(x,y) = 1/(1/x + 1/y + 1/(1-x-y)). phi is concave, being the minimum of the linear functions x a^2 + y b^2 + (1-x-y) c^2 over a+b+c = 1, and its gradient is
phi^2 (1/x^2 - 1/z^2, 1/y^2 - 1/z^2) with z = 1-x-y. For the second part take the tangent plane at (2/9, y0) with y0 = 2/9, 3/9, 7/18, 4/9 for l = 2, 3, 4, 5. There 10 phi = 25/27, 40/39, 28/27, 40/39 = c(2,l)
and the derivative in x is kappa_l > 0. The derivative in y is positive, positive, zero, negative, and y0 is respectively the right end, the right end, an inner point, the left end
of the interval (l-1)/9 <= y <= l/9 of Lemma 1(e). So the y-term of the tangent plane is <= 0 on this interval and p_i <= phi(2/9,y0) + kappa_l (x - 2/9).
N_Y(i) consists of j and one more event, so x <= p_j + 1/9, that is x - 2/9 <= -(1/9 - p_j). Multiply by 10. []
(caps.py repeats this with fractions for all classes, including the caps 80/297 for (1,9).)

## 3. The lines

c(d) = a/b always denotes the cap of the class d, c(h) = c/f that of h. "Rows" is the number of rows in the complete model.

**d19.py:43** (I, 2 rows for each of the 1,242 ordered classes (d,h) of an edge).   a [|G_ij|^2] - b [t_i |G_ij|^2] >= 0   and   a [t_j] - b [t_i t_j] >= 0   on (d,h).
Proof. They are the averages of (a - b t_i) |G_ij|^2 and (a - b t_i) t_j. Lemma 5. []

**d19.py:48** (I, 138 rows: d = (2,l), l = 2,...,5).   With kappa_l = k0/l0:   9 l0 ( a[|G|^2] - b[t_i |G|^2] ) - b k0 ( 10[|G|^2] - 9[t_j |G|^2] ) >= 0   on (d,h).
Proof. It is the average of 9 l0 b |G_ij|^2 ( c(d) - t_i - kappa_l (10/9 - t_j) ). Lemma 5; j is one of the two neighbours of i in Y. []

**d19.py:51** (I, 636 rows, d <= h).   b f [t_i t_j] - a f [t_j] - b c [t_i] + a c [1] >= 0.
Proof. It is the average of (a - b t_i)(c - f t_j). Lemma 5. []

**d19.py:52** (G, 636 blocks, d <= h).   [ [|G_ij|^2], [10 Re<f_i|f_j>] ; [10 Re<f_i|f_j>], [t_i t_j] ] is positive semidefinite.
Proof. Real Gram matrix of the two complex numbers G_ji and sqrt(t_i t_j), since 10 <f_j|f_i> = sqrt(t_i t_j) G_ji. []

**d19.py:63** (I, 44 rows, every class d).   100 R - 90 T - 10 sum_h [100 - 90 (t_i+t_j) + 81 t_i t_j]_{d,h} >= 0.
Proof. The bracket is 100 delta_i delta_j. So the row is 100 E_d[ delta_i (1 - sum of delta_j over N_Y(i)) ] = 100 E_d[ delta_i * sum of delta_j over the events j of Y outside N_Y(i) ],
because the ten delta_j of Y sum to 1. Fact 1. []

**d19.py:70** (I, 24 rows, d <= d').   a (R - Q_Y - Q_Z) - b (T - W_Y - W_Z) >= 0.
Proof. It is E_d[ (a - b t_i)(1 - q_Y - q_Z) ] = E_d[ (a - b t_i) |rho|^2 ]. Lemmas 1(a) and 5. For d = (k,k) the code takes 2 Q_Y, which is the same by (A2). []

**d19.py:71** (G, 24 blocks, d <= d').   [ R - Q_Y - Q_Z, T ; T, 10 T - TM_Y - TM_Z ] is positive semidefinite.
Proof. Average of the real Gram matrix of rho and -sqrt(10 t_i) sigma: |rho|^2 = 1 - q_Y - q_Z, <rho|-sqrt(10 t_i) sigma> = sqrt(10 t_i p_i) = t_i, 10 t_i |sigma|^2 = 10 t_i (1-x-y) = 10 t_i - t_i (m_Y+m_Z). []

**d19.py:73** (I, one row).   20 - 3 * (sum over all d of 100 E_d[ sum of delta_i delta_j over j in N_Y(i) ]) >= 0.
Proof. Every unordered edge {i,j} occurs for two of the pairs (order, i) with j in Y, so the sum is (200/60) e with e = sum of delta_i delta_j over all edges, and the row is 10 (2 - e).
Draw one event from each context independently with the probabilities delta_i (they are nonnegative and sum to 1). e is the expected number of edges between the three events, and three events carry at most two edges. []

**variance19.py:32** (I, 24 rows, d <= d').   a T - b H2 >= 0.     Proof. E_d[ t_i (a - b t_i) ]. []

**variance19.py:48 and :49** (I and G, 68 rows each). For d <= d' = (l,k) consider three sectors, for d = (k,k) only the first and the third:
    neighbours in Y:  K = k,       q = q_Y,          m = m_Y,                 (alpha, beta) = (u, s)
    neighbours in Z:  K = l,       q = q_Z,          m = m_Z,                 (alpha, beta) = (v, s')
    the rest:         K = 11-k-l,  q = 1-q_Y-q_Z,    m = 10 - m_Y - m_Z,      (alpha, beta) = (rho, -sigma).
By Lemma 1, q = |alpha|^2, m = 10 |beta|^2, <alpha|beta> = sqrt(p_i), hence t_i <= m q, and m <= L with L = 10K/9.
:48   a (10K E_d[q] - 9 T) - b (10K E_d[t_i q] - 9 H2) >= 0.
Proof. It is 9 E_d[ (a - b t_i)(L q - t_i) ], and L q >= m q >= t_i. Lemma 5. []
:49   the matrix
    [ 10K E_d[t_i q] - 9 H2,   10K T - 9 E_d[t_i m],   0,             0          ]
    [ 10K T - 9 E_d[t_i m],    10K E_d[m],             9 E_d[t_i m],  9 E_d[m]   ]
    [ 0,                       9 E_d[t_i m],           9 H2,          9 T        ]
    [ 0,                       9 E_d[m],               9 T,           9 R        ]     is positive semidefinite.
Proof. For one root the matrix divided by 9 is the sum of three positive semidefinite matrices:
 (L - m) times the Gram matrix [t_i q, t_i; t_i, m] of sqrt(t_i) alpha and sqrt(10) beta, on the first two places;  the square of the row (0, m, t_i, 1);  t_i (m q - t_i) >= 0 on the first place.
Entries: (1,1) (L-m) t_i q + t_i m q - t_i^2 = L t_i q - t_i^2;  (1,2) (L-m) t_i;  (2,2) (L-m) m + m^2 = L m;  the others come from the row alone. []
For d = (k,k) the first sector stands for both sets of neighbours, whose averages agree by (A2).

**variance19.py:57** (G, 24 blocks, d <= d').   The matrix with the first row H2, W_Y, W_Z, T-W_Y-W_Z and below it the diagonal Q_Y, Q_Z, R-Q_Y-Q_Z is positive semidefinite.
Proof. Average of the Gram matrix of t_i g_i, u, v, rho. The last three are orthogonal, and <g_i|u> = q_Y, <g_i|v> = q_Z, <g_i|rho> = 1-q_Y-q_Z. []

**curvature.py:46** (I, 2,038 rows, one for each type tau in a context up to exchange of i,j and of Y,Z).   100 [1] - 90 [t_i+t_j] + 81 [t_i t_j] - 100 [|H_ji|^2] >= 0   on tau.
Proof. 100 (delta_i delta_j - |H_ji|^2) = 100 (|S g_i|^2 |S g_j|^2 - |<S g_j|S g_i>|^2). Lemma 2(c),(e). []

**curvature.py:47** (G, 2,038 blocks).   With A = 40 ([10 Re<P_Y f_i|P_Z f_j>] + [10 Re<P_Z f_i|P_Y f_j>]) - 9 [t_i t_j] the matrix [ 10[t_i] - 9[t_i t_j], A ; A, 10[t_j] - 9[t_i t_j] ] is positive semidefinite.
Proof. 10 sqrt(p_i p_j) = sqrt(t_i t_j) and Lemma 2(c) give A = [ 10 sqrt(t_i t_j) Re H_ji ], because Re<P_Y f_i|P_Z f_j> = sqrt(p_i p_j) Re<g_j|P_Z P_Y|g_i>. The block is the average of the
Gram matrix of sqrt(10 t_i) S g_j and sqrt(10 t_j) S g_i, with 10 t_i delta_j = 10 t_i - 9 t_i t_j. []

**curvature.py:49** (I, 4,076 rows).   16 [1] - 9 [t_i+t_j] + 54 [10 Re<P_Y f_i|P_Z f_j>] >= 0,  and the same with Y and Z exchanged.
Proof. Average of the expression of Lemma 3. []

**curvature.py:62** (G, 2,038 blocks).   With beta = <g_j|P_Y|g_i>, gamma = <g_j|P_Z|g_i>, the matrix
    [ 10 [t_i t_j],                 10 [10 Re<f_j|P_Y f_i>],   10 [10 Re<f_j|P_Z f_i>],   A                         ]
    [ 10 [10 Re<f_j|P_Y f_i>],      10 [|beta|^2],             10 [Re conj(beta) gamma],  10 [Re conj(beta) H_ji]   ]
    [ 10 [10 Re<f_j|P_Z f_i>],      10 [Re conj(beta) gamma],  10 [|gamma|^2],            10 [Re conj(gamma) H_ji]  ]
    [ A,                            10 [Re conj(beta) H_ji],   10 [Re conj(gamma) H_ji],  10 [|H_ji|^2]             ]
is positive semidefinite; the row and column of beta (gamma) is left out if tau has no common neighbour in Y (Z), because then beta = 0 (gamma = 0).
Proof. Average of the real Gram matrix of the four complex numbers sqrt(10) (sqrt(t_i t_j), beta, gamma, H_ji), with 10 <f_j|P f_i> = sqrt(t_i t_j) <g_j|P|g_i>. []

**curvature.py:69** (E, one row).   60 sum_d K_d - 54 sum_d W_Y(d) - 16 X5 + 54 = 0,   where K_d = 9 sum over tau with first degree d of [Re conj<g_j|P_Y|g_i> H_ji]_tau.
Proof. By (A1) 60 sum_d K_d = sum over the orders of sum_{i != j in X} Re <g_i|P_Y|g_j><g_j|H|g_i> = sum over the orders of ( Re tr(P_X P_Y P_X H) - sum_{i in X} q_Y(i) (1 - 9 p_i) ), by Lemma 2(b).
Each ordered pair (X,Y) belongs to one order, so the first sum is Q + 16 X5 - 54 (Lemma 4a) and the sum of all q_Y(i) is Q. The remaining term is 9 sum p_i q_Y(i) = 0.9 sum t_i q_Y(i) = 0.9 * 60 sum_d W_Y(d) = 54 sum_d W_Y(d). []

**curvature.py:71** (I, one row).   10 (160 X5 - 16 (D+2C) + 8 Q - 207) - 3 sum_d ( 100 E_d[1] - 180 E_d[t_i] + 81 E_d[t_i^2] + 100 E_d[ sum of |H_ji|^2 over j in X, j != i ] ) >= 0.
Proof. The sum over d is sum_d E_d[ 100 delta_i^2 + 100 sum_{j != i} |H_ji|^2 ] = (100/60) * 2 * sum over X of |P_X H P_X|^2 (Hilbert-Schmidt norm; every X is first in two orders, and H_ii = delta_i).
By Lemma 4(b) the row equals 10 ( tr F H^2 - sum_X |P_X H P_X|^2 ) = 10 sum_X ( |H P_X|^2 - |P_X H P_X|^2 ) = 10 sum_X |(1-P_X) H P_X|^2 >= 0. []

**pair_charge.py:26** (I, 636 rows, edges with d <= h).   100 [1] - 90 [t_i+t_j] + 81 [t_i t_j] - 100 [|H_ji|^2] >= 0,  where 100 [|H_ji|^2] is written as the quadratic form of (1,-9,-4,-4,4) in the matrix 100 [Re conj(c_a) c_b].
Proof. H_ji = c_0 - 9 c_1 - 4 c_2 - 4 c_3 + 4 c_4 by Lemma 2(d). Then Lemma 2(e). The matrix has the entries 100[|G|^2], 10[10 Re<f_i|f_j>], [t_i t_j] in the places (0,0), (0,1), (1,1) and 10 edge_comm elsewhere. []

**pair_charge.py:add:18** (G, 636 blocks, edges with d <= h).   [ 10[t_i] - 9[t_i t_j], B ; B, 10[t_j] - 9[t_i t_j] ] with B = [10 sqrt(t_i t_j) Re H_ji] is positive semidefinite.
Proof. As for curvature.py:47, Gram matrix of sqrt(10 t_i) S g_j and sqrt(10 t_j) S g_i. B is the row (0,1,0,0,0) times the same matrix times (1,-9,-4,-4,4), since 100 c_1 H_ji = 10 sqrt(t_i t_j) H_ji. []

**pair_charge.py:50** (G, 88 blocks: every class d, once for the set N = N_Y(i) and once for the set N = Y without N_Y(i)).
Let x_1 = rho, x_2 = u, x_3 = v, each projected off psi, and D_N = sum of delta_j over j in N. The block is
    100 E_d[ D_N Re<x_a|x_b> - sum over j in N of Re conj<S g_j|x_a> <S g_j|x_b> ],   a, b = 1, 2, 3.
Proof of positivity. For each j the matrix delta_j <x_a|x_b> - conj<S g_j|x_a><S g_j|x_b> is positive semidefinite by Cauchy-Schwarz, because |S g_j|^2 = delta_j.
Proof that this is the block of the code.
 (i) By Lemma 1(a),(c) Re<x_a|x_b> is the entry of diag(1-q_Y-q_Z, q_Y, q_Z) - p_i e e^T with e = (-1,1,1).
 (ii) For N = N_Y(i), D_N = k - 9x, so the averages of 100 D_N times 1, p_i, q_Y, q_Z are 100k R - 90 M_Y, 10k T - 9 TM_Y, 100k Q_Y - 90 E_d[m_Y q_Y], 100k Q_Z - 90 E_d[m_Y q_Z].
      The two last moments are 8 qm(d,1) and, by (A2), 8 qm(d',0). For the complement subtract from 100 R, 10 T, 100 Q_Y, 100 Q_Z, because the ten delta_j of Y sum to 1.
 (iii) For j in Y and any x: <S g_j|x> = <g_j|2F-3|x> - 3 sqrt(p_j)<psi|x> = 2<g_j|P_X x> + 2<g_j|P_Z x> - <g_j|x> - 3 sqrt(p_j)<psi|x>, and S does not see the projection off psi. With c_1 = sqrt(p_i p_j):
      u:      2(<g_j|u> - <g_j|U>) + 2<g_j|z> - <g_j|u> - 3 c_1 = <g_j|u> - 2 c_2 + 2 c_4 - 3 c_1,
      v:      2(<g_j|v> - <g_j|V>) + 2<g_j|v> - <g_j|v> - 3 c_1 = 3 <g_j|v> - 2 c_3 - 3 c_1,
      g_i:    2<g_j|F|g_i> - 3 G_ji - 3 c_1 = G_ji + 2<g_j|v> - 3 c_1       (as <g_j|F|g_i> = 2 G_ji + <g_j|v>).
      For j adjacent to i, <g_j|u> = G_ji = c_0 and <g_j|v> = 0. For the others G_ji = 0, <g_j|u> = 0 and <g_j|v> = <g_j|w> =: c_0'. With rho = g_i - u - v the rows of coefficients are
          adjacent:      rho (0,3,2,2,-2),    u (1,-3,-2,0,2),   v (0,-3,0,-2,0)     in  (c_0, c_1, c_2, c_3, c_4)
          not adjacent:  rho (-1,3,2,2,-2),   u (0,-3,-2,0,2),   v (3,-3,0,-2,0)     in  (c_0', c_1, c_2, c_3, c_4).
 (iv) Edges: 100 E_d[ sum over N_Y(i) of Re conj(c_a) c_b ] is ten times the sum of the edge matrices over h, by (A1). The model has the edge matrix only for d <= h; for the reversed edge
      c = (G_ji, c_1, <g_j|U>, <g_j|V>, <g_j|z>) turns into the conjugate of (c_0, c_1, c_2, -c_4, -c_3): with U_j, V_j, z_j the vectors of the root j, <g_i|U_j> = <g_i|(1-P_Y)P_X|g_j> = G_ij - <g_i|P_Y P_X|g_j> = conj <g_j|U>,
      <g_i|V_j> = -<g_i|P_Y P_Z|g_j> = -conj <g_j|P_Z P_Y|g_i>, <g_i|z_j> = <g_i|P_Z P_X|g_j> = conj <g_j|P_X P_Z|g_i> = -conj <g_j|V>.
 (v) Non-neighbours: the entries with a, b >= 2 are the variables nonedge_comm. w lies in the span of Y and vanishes on N_Y(i), so the sums with c_0' are inner products with w over all of Y:
      <w|w>, <w|psi> sqrt(p_i) = p_i, <w|U> = -<w|P_X u>, <w|V> = |w|^2 - <w|P_X v>, <w|z>;  their averages are C(d'), T/10, -comm_uw(d), C(d') - comm_uz(d'), X(d).
      The sums with c_1 are sqrt(p_i) times (<psi|U>, <psi|V>, <psi|z>, or sqrt(p_i)<psi|psi> for c_1 itself) = (0, 0, sqrt(p_i), sqrt(p_i)) minus the part over N_Y(i), which is in the edge matrix.
      (<psi|U> = <psi|u> - <psi|P_X u> = 0.) []

## 4. Confirmation

1. *The rows are the ones stated.* expected.py writes down every row of section 3 from the names of the variables, for all types and classes, without calling the model code, and compares the integer coefficients with the stored rows.
   All 15,723 rows and blocks agree, none is missing, none is left over. small.py runs elem.problem itself on 14 classes: the same agreement.
2. *The witnesses are identities.* direct.py computes the right-hand sides of section 3 (the explicit vectors, the products of nonnegative factors, the two vectors of Lemma 3, |(1-P_X) H P_X|^2 for curvature.py:71) from G_ij, p_i and the graph only, with projections
   applied to coefficient vectors. compare.py compares them with M.value(row,x) for all rows on formal configurations (complex F).
   - 296 graphs (cov.npz) found by a random walk over maximal triangle-free graphs whose pair types all belong to the model (walk.py, cover.py). They contain 4,546 of the 4,924 pair types and 42 of the 44 degree classes.
   - 28 configurations of the common test bench (stored and random graphs, with and without single-neighbour events): largest relative deviation 4.3e-15 (bench.log).
   - forced.py, forced4.py: triangle-free graphs built around each pair type that was still missing. After that every row of a single pair type has been compared with a nonzero value.
   Largest deviation relative to the size of the terms: 8.4e-15 over all lines. Numbers per line (tests with a nonzero value on the 296 graphs, largest relative deviation):

        d19.py          :43  92,570  6e-16    :48  2,667  2e-16    :51  23,611  2e-16    :52  23,611  8e-16    :63  7,239  2e-16    :70  3,905  2e-16    :71  3,905  7e-16    :73  296  4e-16
        variance19.py   :32   3,905  3e-16    :48 11,144  4e-16    :49  11,144  5e-15    :57   3,905  5e-16
        curvature.py    :46  32,683  2e-15    :47 32,683  3e-15    :49  65,366  8e-15    :62  32,683  8e-15    :69    296  1e-15    :71    296  1e-15
        pair_charge.py  :26  23,611  4e-15    :18 23,611  7e-15    :50  14,478  2e-15

3. *Traces.* traces.py compares curvature.py:71 with 10 (16 tr F(F-3/2)^4 off psi - sum_X |P_X 4E^2 P_X|^2) computed from the 30x30 matrix G, the polynomial of Lemma 4(b) with 16 tr F E^4, and Lemma 4(a) with the matrix trace. Example (graphs2.txt:1): row -7882.1432783127, direct -7882.1432783127. The table of words is counted by enumeration.
4. *Exact checks.* sos49.py: the identity of Lemma 3 in rational numbers. caps.py: the caps and the slopes kappa_l in rational numbers.
5. *True paradoxes.* positive.py evaluates the pointwise inequalities (Lemma 1d, caps, |H_ji|^2 <= delta_i delta_j on edges and in a context, the 2x2 and 3x3 Gram matrices, Lemma 3, tr F H^2 >= sum |P_X H P_X|^2) on H33 and ten blow-ups, one of them complex, with contexts of 9 to 30 events:
   none is violated, and all except Lemma 3 and 1-q_Y-q_Z >= 0 are attained with equality somewhere, so the constants cannot be off.

## 5. Special cases

- *Equal degree classes.* d = h on an edge: [.]_{d,d} contains both orientations of the edge, and so does E_d of the sum over neighbours; no factor 2 arises. Met for 20 of the 22 classes without and 4 of the 8 with a leaf on the walks, the others in forced.py.
  d = (k,k): the code uses twice the average over N_Y(i) for the sum over both sets, correct by (A2). All four classes (2,2), (3,3), (4,4), (5,5) met in every line.
- *Types fixed by the exchange of Y and Z* (n = m and {d',e'} = {d,e}): norm and path_mix have one variable for both contexts. The names of the two indices were compared for all types; all 68 such types met with nonzero values.
- *No common neighbour.* n = 0 or m = 0: beta or gamma vanishes identically and is left out of curvature.py:62, the block shrinks to order 3 or 2. All such shapes met.
- *Events with one neighbour.* Lemma 1 holds with k = 1 (x = p_j, 0 <= x <= 1/9). In variance19.py the sector then has L = 10/9. Met for all classes (1,l), l = 3,...,9.
- *Complement empty.* 1-x-y > 0 by Lemma 1(d), so the third sector never degenerates; for k+l = 10 it has L = 10/9.
- *Never met with a nonzero value:* 16 rows and blocks that sum over the class (1,2) or (2,1): d19.py:63 (2), :70 (1), :71 (1), variance19.py:32 (1), :48 (3), :49 (3), :57 (1), pair_charge.py:50 (4). The proofs cover them, and for a genuine realization they are 0 >= 0,
  because the class is empty: let i have the single neighbour b in Y and the two neighbours c1, c2 in Z. By fact 7, N_Z(b) = Z without c1, c2. All neighbours of b in X have their Z-neighbours in {c1,c2} (no triangle), so by fact 6 there is only one, i itself.
  Then <f_i|f_b> = p_i = p_b, so g_i = g_b, and an event of Z that is not orthogonal to g_i forms a triangle with i and b. Contradiction.

## 6. What this part takes over

- Facts 1, 4, 5 (caps). The table of caps was re-derived from fact 5 for all classes without a leaf and for (1,9); the value 2/5 for a leaf is fact 4.
- The list of pair types is complete for every genuine realization (facts 2, 4, 6, 7).
- That the variables have the values of evalmodel.py is not an assumption: that file is their definition. The relations between variables that pair_charge.py:50 uses for the non-neighbours are proved in (v) above.

Remarks, without effect on any row. The function `cap` in d19.py is replaced by the one of elem.py before use, so its table and comments (5/9 for (2,7), note 71) do not apply. With dimension19 = False the last lines of d19.py (:77) are not executed and are not part of the model.

## 7. Files

    lines.py      list of the lines                        expected.py   all rows from the statements, exact comparison
    direct.py     witnesses from G, p and the graph        compare.py    witnesses against the stored rows (compare.py OUT.pkl spec ...)
    walk.py, cover.py, cov.npz   graphs                    forced.py, forced4.py   missing pair types
    shapes.py     coverage by shape                        small.py      the code on 14 classes
    traces.py     curvature.py:69, :71                     sos49.py      Lemma 3 (sos49_find.py: how it was found)
    caps.py       Lemma 5                                  positive.py   true paradoxes
Every script runs with one thread and less than 0.4 GB; run them in search/minimality_work/round10/elementary/review/energies/ with python3, compare.py on many graphs in the background.
