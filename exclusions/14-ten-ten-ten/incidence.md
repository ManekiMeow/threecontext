# Sums over neighbours as vectors, and the two spectral bounds

Part "incidence and spectrum" of the review: incidence.py, incidence_projection.py and the two spectral input facts (no. 8 of section B).

**Result.** All 15 code lines (351 rows and blocks) are valid for every realization with three contexts of ten events, in every dimension, over the reals or the complex numbers.
Both spectral facts are true. Section 5 proves them together from two hypotheses only: triangle-freeness and rank ten of each context.
No statement on the dimension or on intersections of the contexts is needed. No error was found.

Sections 1-5 are written as proofs. Section 6 says how each item was confirmed, section 7 lists remarks and what is taken from other parts.

## 1. Notation and elementary facts

Phases are chosen so that <g_i|psi> = sqrt(p_i) > 0, hence f_i = sqrt(p_i) g_i. The inner product <x|y> is linear in y. A, B, C also denote the projections onto
the spans of the contexts, Psi the projection onto psi, F = A+B+C. Put

    S = 2F - 3 - 3 Psi,        delta_i = 1 - 9 p_i,        so S psi = 0 and S^2 = 4F^2 - 12F + 9 - 9 Psi.

**Averages.** <<X>> = (1/60) sum of X over the six orders (A,B,C) of the contexts and the ten events i of the first one. <<X>>_h is the same sum restricted to the
pairs (order, i) for which i has h[0] neighbours in B and h[1] in C. No normalization by the frequency. Inside averages *every inner product means its real part*.
rev h = (h[1],h[0]). An ordered class h occurs in the model if h[0]+h[1] <= 10 and h is not (1,1), 44 classes, 24 up to exchange.

**Vectors at the root.** For an order (A,B,C) and i in A let N_B, N_C be the neighbours of i in B, C and

    n = sum_{y in N_B} f_y,   m = sum_{z in N_C} f_z,   mu_B = ||n||^2 = sum_{y in N_B} p_y,   mu_C = ||m||^2,
    u = B g_i,  v = C g_i,  z = C u,  w = B v,  U = (1-A)u,  V = (1-A)v,
    (W_0,...,W_8) = (f_i, n, m, B f_i, C f_i, C n, B m, C B f_i, B C f_i).

For y in B put Y_y = <g_y|g_i>, r_y = sqrt(p_i p_y), and x_y = <g_y|x> for a vector x. k_X(i,j) is the number of common neighbours of i, j in the context X.

**Facts used again and again.**

(F1) *Zeros.* Nonadjacent events are orthogonal. If y in N_B(i) and z in N_C(i), then y, z are not adjacent (no triangle). So span N_B(i) and span N_C(i) are orthogonal.
Adjacent events of A and B have no common neighbour in C.

(F2) *Projections.* B f_i = sum_{y in N_B} g_y <g_y|f_i> lies in span N_B(i), and C f_i in span N_C(i). With (F1): <n|m>, <n|C f_i>, <m|B f_i>, <B f_i|C f_i>, <u|v> vanish.
If y in N_B(i) then w_y = <g_y|C g_i> = 0. If y in B is not adjacent to i then Y_y = 0 and U_y = -<g_y|A B g_i>.

(F3) *State.* X psi = psi for X = A, B, C. So <psi|Q f_i> = p_i for every product Q of the three projections, <psi|n> = <psi|C n> = mu_B, <psi|m> = <psi|B m> = mu_C,
(1-A) psi = 0. The sum of the f_y over a context is psi, and sum_{y in B} delta_y = 10 - 9 = 1.

(F4) *Relabelling.* A sum over all six orders does not change when the names A, B, C are permuted in the summand. In particular <<X>>_h = <<X'>>_{rev h}, where X' arises from X by
exchanging B and C, and in a sum over pairs (i in A, y in B) the names of the two events may be exchanged together with A and B.

(F5) *Choose the common neighbour first.* For a product Q of projections, expand n and m, collect the pairs of events with the number of their common neighbours, and rename:

    << <n|Q|n> >> = << sum_{j in A} k_B(i,j) <f_j|Q'|f_i> >>,       Q' = Q with A, B exchanged,
    << <n|Q|m> >> = << sum_{y in B} k_C(i,y) <f_i|Q''|f_y> >>,      Q'' = Q with A -> C, B -> A, C -> B.

In the first line j = i occurs, with k_B(i,i) = h[0]. In the second line only nonadjacent y contribute, by (F1).

(F6) *Lemma 1.1:* ||S g_i||^2 = delta_i. Indeed S g_i = 2u + 2v - g_i - 3 sqrt(p_i) psi, u and v are orthogonal, <g_i|u> = ||u||^2, <g_i|v> = ||v||^2, and psi has the product
sqrt(p_i) with g_i, u, v. Expanding, the terms with ||u||^2+||v||^2 cancel and 1 + 9p_i - 24p_i + 6p_i remains. In particular delta_i >= 0 (fact 1). Also S f_i = 2B f_i + 2C f_i - f_i - 3p_i psi has norm^2 p_i delta_i.

(F7) *Trace bound.* Let N be a set of events of one context and Delta = sum_{y in N} delta_y. For vectors x_1, x_2, ... in span N

    Delta Gram(x_a) - Gram(S x_a) is positive semidefinite,

because the compression of S^2 to span N is positive with trace sum_{y in N} ||S g_y||^2 = Delta. For a whole context X the trace is 1 and X S^2 X annihilates psi. So
X S^2 X <= X - Psi.

(F8) *S^2 between two contexts.* For i in A, y in B

    <g_y|S^2|g_i> = Y_y + 4 w_y - 9 r_y - 4 (U_y + V_y - z_y).                                                               (1)

Proof: <g_y|F|g_i> = 2Y_y + w_y. The nine products in F^2 give Y (AA, BA, BB), w_y (CA, CC, BC), <g_y|Au> = Y_y - U_y (AB), <g_y|Av> = w_y - V_y (AC), z_y (CB), together
4Y_y + 4w_y - U_y - V_y + z_y. Insert this in S^2 = 4F^2 - 12F + 9 - 9 Psi.
In the same way for two events i, j of A

    <f_j|S^2|f_i> = 4(<B f_j|C f_i> + <C f_j|B f_i>) - 9 p_i p_j   (j different from i),     <f_i|S^2|f_i> = p_i delta_i.            (2)

(F9) *Caps.* 10 p_i <= cap(h) = aa/bb. By fact 5 cap(h) is ten times the maximum of 1/(1/x+1/y+1/(1-x-y)) for (h[0]-1)/9 <= x <= h[0]/9, (h[1]-1)/9 <= y <= h[1]/9, for a class with a 1 the
smaller number 2/5 (fact 4) except for (1,9). The table, recomputed exactly (caps.py): (2,2) 25/27, (2,3) 40/39, (2,4) 28/27, (2,5) 40/39, (2,6) 25/27, (2,7) 20/27, (2,8) 14/27, (3,5) 200/189,
(3,6) 25/27, (3,7) 2/3, (4,5) 40/39, (4,6) 50/69, (5,5) 20/27, (1,9) 80/297, (1,b) 2/5, otherwise 10/9.

## 2. The tables from which the rows are built

For each ordered class h (all inner products real parts):

    r[h] = <<1>>_h,   t[h] = 10<<p_i>>_h,   q[h] = <<||B g_i||^2>>_h,   w[h] = 10<<||B f_i||^2>>_h,   K[h] = <<||A B g_i||^2>>_h,   U[h] = <<<A B g_i|A C g_i>>>_h
    T_ab[h] = 10 << <W_a|W_b> >>_h,     A_ab[h] = 10 << <A W_a|A W_b> >>_h,     P_ab[h] = 100 << <W_a|psi><psi|W_b> >>_h,     a, b = 0..8
    R_ab[h] = 100 << <S W_a|S W_b> >>_h,   a, b = 1..4
    G_ab[h] = 10 << sum_{y in N_B(i)} Re conj(c_a) c_b >>_h,        c = (Y_y, r_y, U_y, V_y, z_y),    a, b = 0..4
    N_ab[h] = 10 << sum_{y in B, not adjacent to i} Re conj(c_a) c_b >>_h,        c = (w_y, r_y, U_y, V_y, z_y).

The entries of these tables that are not variables by definition are the following identities.

* T: T_ab = 0 for a in {1,3}, b in {2,4,6,8}, for a in {2,4}, b in {5,7}, and for a = 0, b in {5,6,7,8}. By (F2), since for example <n|B m> = <n|m> and <f_i|C n> = <C f_i|n>.
  For a, b in {1,3} T_{a,b+4} = T_{a+4,b+4} as <W_a|C W_b> = <C W_a|C W_b>, for a, b in {2,4} the same with B. T_55 is <<sum_{y in N_B(i)} <n|C f_y>>>_h, a sum over adjacent pairs.
* A: A_0b = T_0b as A f_i = f_i. <A n|A B f_i> = <n|B f_i> - <n|(1-A)B f_i>, and <n|(1-A)B f_i> = sum_{y in N_B} r_y U_y. So A_13[h] = T_13[h] - G_12[h], in the same way
  A_14[h] = T_14[h] - G_13[h], and by exchange of B and C A_24[h] = T_24[h] - G_12[rev h], A_23[h] = T_23[h] - G_13[rev h].
* P: by (F3) <psi|W_a> is p_i for a = 0,3,4,7,8, mu_B for a = 1,5 and mu_C for a = 2,6. <<p_i mu_B>>_h = <<sum_{y in N_B} r_y^2>>_h = G_11[h]/10.
* R: S W_a = 2A W_a + 2W_{a+4} - W_a - 3 Psi W_a for a = 1..4, since W_a lies in the span of B or C and the other projection gives W_{a+4}. In the product of two such vectors the terms
  <A W_a|A W_b> have the coefficient 4-2-2 = 0 and the terms with Psi the coefficient -6-6+3-6-6+3+9 = -9. Hence

      R_ab = 10 (T_ab + 4T_{a+4,b+4} - 2T_{a+4,b} - 2T_{a,b+4} + 4A_{a+4,b} + 4A_{a,b+4}) - 9 P_ab.                          (3)

* N (y runs over all of B for a sum with w_y, by F2): N_00 = 10<<||w||^2>>_h, N_01 = 10<<sqrt(p_i)<psi|w>>>_h = t[h], N_02 = 10<<<w|U>>>_h = -10<<<A u|w>>>_h as <u|w> = <u|v> = 0,
  N_03 = 10<<||w||^2 - <A v|w>>>_h, N_04 = 10<<<w|z>>>_h. The full sum over B of r_y U_y or r_y V_y is sqrt(p_i)<psi|U> = 0 or sqrt(p_i)<psi|V> = 0, that of r_y z_y or r_y^2 is p_i.
  So N_11 = t - G_11, N_12 = -G_12, N_13 = -G_13, N_14 = t - G_14.

Seven sums occur in both files (all with weight as in <<.>>):

    d/10 = <<||n||^2>> = <<h[0] p_i>>,                              B/10 = <<||A n||^2>> = << sum_{j in A} k_B(i,j) <f_j|B f_i> >>,
    C/10 = <<||C n||^2>> = << sum_{j in A} k_B(i,j) <f_j|C f_i> >>,     a/10 = << <A n|A m> >> = << sum_{y in B} k_C(i,y) <f_y|C f_i> >>,
    e/10 = << <C n|B m> >>,      b/10 = << sum_{y in B} k_C(i,y) r_y^2 >> = << mu_B mu_C >>,      c/10 = << sum_{y in B} k_C(i,y)^2 r_y^2 >>.

The first is a count of adjacent pairs, the others are (F5) with Q = A, C, A and with <f_y|psi><psi|f_z> for b. In the sums over j in A the term j = i is h[0]||B f_i||^2, h[0]||C f_i||^2. The code adds it as
h[0] w[h] and h[0] w[rev h]. The remaining nine partners j enter with weight 9 times the pair average, the ten partners y in B with weight 10.

## 3. incidence.py

**E 55** (44 rows, one for each ordered class h). G_14[h] = T_57[h], that is

    10 << sum_{y in N_B(i)} r_y z_y >>_h = 10 << <C n|C B f_i> >>_h.

*Proof.* r_y z_y = <f_y|C B f_i>. The sum over N_B(i) is <n|C B f_i> = <C n|C B f_i>. QED

**I 58** (44 rows, one for each h).

    10 << delta_i sum_{y in B, not adj. i} delta_y  -  sum_{y in B, not adj. i} |<g_y|S^2|g_i>|^2 >>_h >= 0.

*Proof.* By Cauchy and Lemma 1.1 |<S g_y|S g_i>|^2 <= delta_y delta_i for each y. *Row.* By (1) with Y_y = 0 the second sum is the value of the quadratic form N[h] at (4,-9,-4,-4,4). For the first,
sum_{y in B} delta_y = 1 gives delta_i minus the sum over the neighbours, that is 10 r[h] - 9 t[h] minus the averages of 100 (1 - 9p_i - 9p_y + 81 p_i p_y) over adjacent pairs
(ten partners times the scale 10). QED

**G 64** (one 5 x 5 block).

    10 << sum_{y in B, not adj. i} Gram(w_y, r_y, U_y, V_y + z_y, k_C(i,y) r_y) >>,       Gram(c) = matrix Re conj(c_a) c_b.

*Proof.* The matrix is a sum of Gram matrices of numbers, so it is positive semidefinite. The first four rows and columns are the sum of N[h] over h with V and z added. *Last column.* As k_C(i,y) = 0 for neighbours y,
all sums may run over y in B. r_y w_y = <f_y|C f_i> gives a. r_y^2 gives b. For the others use (F5) with Q'' on the right:

    sum k_C r_y U_y = - sum k_C <f_y|A B f_i>,     << sum k_C <f_i|B A|f_y> >> = << <n|C B|m> >> = e/10,                                       so the entry is -e;
    sum k_C r_y V_y = sum k_C <f_y|C f_i> - sum k_C <f_y|A C f_i>,    << sum k_C <f_i|C A|f_y> >> = << <n|A B|m> >> =: alpha/10,          so the V part is a - alpha;
    sum k_C r_y z_y = sum k_C <f_y|C B f_i>,     << sum k_C <f_i|B C|f_y> >> = << <n|C A|m> >> = << <C n|A m> >> = alpha/10 (exchange B, C), so the z part is alpha.

The entry of V+z is a. The corner is c. So the column is (a, b, -e, a, c) as in the code. QED

**G 72** (two 2 x 2 blocks, s = +1 and s = -1). With X = (1-A)(n + s m) and Z = U + s V the block is

    5 << [ ||X||^2 , 3 sqrt(p_i)<X|Z> ; 3 sqrt(p_i)<X|Z> , ||Z||^2 ] >>  =  5 << Gram(X, 3 sqrt(p_i) Z) >> + 5 << diag(0, delta_i ||Z||^2) >>.

*Proof.* Both terms on the right are positive semidefinite by fact 1. *Entries.* ||(1-A)n||^2 + ||(1-A)m||^2 + 2s<(1-A)n|(1-A)m> has the average 2(d-B)/10 - 2s a/10, as <n|m> = 0. This gives d - B - s a.
sqrt(p_i)<n|U> = sum_{y in N_B} r_y U_y has the average (sum_h G_12)/10, sqrt(p_i)<n|V> the average (sum_h G_13)/10. By exchange of B and C <m|V> and <m|U> give the same numbers.
So the off-diagonal entry is 3 sum_h (G_12 + s G_13). Finally <<||U||^2>> = <<||V||^2>> = sum_h (q - K), <U|V> = <u|v> - <Au|Av> = -<Au|Av>, which gives 10 sum_h (q - K - s U). QED

**G 79** (one 3 x 3 block).

    100 << Gram( (1-A)(n+m), f_i - p_i psi, S f_i ) >>.

*Proof.* Entries: (1,1) is 20(d - B - a) as above. (1,2) is 0, as f_i and psi lie in A. (1,3): S f_i = 2B f_i + 2C f_i plus a vector in A, so it is
200 <<sqrt(p_i)<n+m|U+V>>> = 40 sum_h (G_12 + G_13). (2,2): 100<<p_i - p_i^2>> = 10 - 100<<p_i^2>>, since <<p_i>> = 1/10. (2,3): S psi = 0, so it is
100<<<f_i|S f_i>>> = 100<<2||B f_i||^2 + 2||C f_i||^2 - p_i - 3p_i^2>> = 40 sum_h w[h] - 10 - 300<<p_i^2>>. (3,3): 100<<p_i delta_i>> = 10 - 900<<p_i^2>>. QED

## 4. incidence_projection.py

**E 48** (two rows).

    10 << <A B f_i|A C n> - <A n|A B C f_i> >> = 0,          10 << <A B f_i|A B m> - <B m|C B f_i> >> = 0.

*Proof.* The first products are sums over adjacent pairs: sum_{y in N_B(i)} <f_i|B A C|f_y>. Exchanging the names of the two events and of A, B gives sum_{y in N_B(i)} <f_y|A B C|f_i> = <A n|A B C f_i>.
In the same way <A B f_i|A B m> = sum_{z in N_C(i)} <f_i|B A B|f_z>. Exchange the names of i, z and of A, C: sum_{z in N_C(i)} <f_z|B C B|f_i> = <B m|C B f_i>. QED
(The code sums A_35 - A_18 over h <= rev h and adds A_46 - A_27 for h < rev h. The latter is the former in the class rev h. The same for A_36 - T_67.)

**E 49** (four rows).

    sum_h A_11 = B,     sum_h A_12 = a,     sum_h T_15 = C,     sum_h R_11 = 100 << sum_{j in A} k_B(i,j) <f_j|S^2|f_i> >>.

*Proof.* The first three are the double counts of section 2, T_15 = 10<<<n|C n>>>. The fourth is (F5) with Q = S^2, which is symmetric in A, B. By (2) the term j = i is h[0](p_i - 9p_i^2), in total
10 d - 900<<h[0]p_i^2>>, and the terms j different from i give 9 k_B (40 [10<B f_j|C f_i> + 10<C f_j|B f_i>] - 9 [100 p_i p_j]) times the pair average, as in the code. QED

**G 54** (one 6 x 6 block).

    800 << sum_{y in B, not adj. i} Gram(w_y, r_y, U_y, V_y, z_y, k_C(i,y) r_y) >>.

*Proof.* As for G 64, now with V and z separate. The last column is 80(a, b, -e, a - alpha, alpha, c), alpha = 10<<<A n|B m>>>. *Value of alpha.* Expand <S n|S m> with S n = 2A n - n + 2C n - 3 Psi n and
S m = 2A m - m + 2B m - 3 Psi m. The products <n|m>, <n|B m>, <C n|m> vanish, <A n|A m> has the coefficient 4-2-2 = 0 and the state part is -9 mu_B mu_C. So

    <S n|S m> = 4<A n|B m> + 4<C n|A m> + 4<C n|B m> - 9 mu_B mu_C,      sum_h R_12 = 80 alpha + 40 e - 90 b.

The code uses 80 alpha = sum_h R_12 - 40 e + 90 b. QED

The next lines are built for each class h, for h <= rev h only (24 classes). For h > rev h the block is the one of rev h with B and C exchanged.

**G build_degree:102** (24 blocks). For i, j in A let kappa(i,j) = (min(2,k_B), min(2,k_C), degrees of j), and s_kappa the sum of the f_j over the j different from i with this value.

    10 << Gram( A W_0, ..., A W_8, s_kappa1, s_kappa2, ... ) >>_h.

*Proof.* It is a Gram block of vectors in A. As s_kappa lies in A, <A W_a|s_kappa> = <W_a|s_kappa>, so the last columns are those of the unprojected block:
<n|f_j>, ..., <C n|f_j> = <n|C f_j>, <B m|f_j> = <m|B f_j>, <C B f_i|f_j> = <B f_i|C f_j>, <B C f_i|f_j> = <C f_i|B f_j>, and <f_i|f_j> = 0. Different s_kappa are orthogonal with norm^2 sum p_j. QED

**G 103** (24 blocks): 100 << Gram( (A - Psi) W_a, a = 0..8 ) >>_h = 10 A[h] - P[h]. **G 104** (24 blocks): 10 << Gram( (1-A) W_a, a = 1..8 ) >>_h = T[h] - A[h].
*Proof.* A - Psi and 1 - A are projections, as psi lies in A. QED

**G 124** (44 blocks 2 x 2: (h, X = B) with indices {1,3} and, if h is not rev h, (h, X = C) with indices {2,4}).

    100 << matrix of <W_a|X - Psi - X S^2 X|W_b> >>_h = 10 T - P - R      on these indices.

*Proof.* n and B f_i lie in B, m and C f_i in C. The operator is positive by (F7). The entries are the tables of section 2. QED

**G 130** (44 blocks, same indices). Let N = N_B(i), Delta = sum_{y in N} delta_y = h[0] - 9 mu_B and x = (n, B f_i) for X = B, with C, m, h[1] for X = C. The block is

    100 bb << Delta Gram(x) - Gram(S x) >>_h + diag( 0 , 10 << (aa - 10 bb p_i) Delta ||X g_i||^2 >>_h ).

*Proof.* n and B f_i lie in span N, so the first term is positive by (F7). The second is nonnegative by the cap (F9) and Delta >= 0. *Entries.* 100<<Delta <n|W_b>>>_h = 10 h[0] T_1b - 9 P_1b, since
<n|W_b> = <psi|W_b> for W_b in span N, b = 1, 3. In the last diagonal entry the term 100 bb <<Delta ||B f_i||^2>> cancels against the cap term and leaves aa 10<<(h[0] - 9mu_B)||B g_i||^2>>_h - bb R_33. QED

**I build_degree:131** (44 rows, same cases).

    100 << (1 - Delta)(1 - mu_B) - ||S n||^2 >>_h >= 0.

*Proof.* psi - n is the sum of the f_y over the y in B that are not adjacent to i. Their deficits sum to 1 - Delta and ||psi - n||^2 = 1 - mu_B. As S psi = 0, (F7) gives
||S n||^2 = ||S(psi - n)||^2 <= (1 - Delta)(1 - mu_B). *Entries.* (1 - h[0] + 9mu)(1 - mu) = (1 - h[0]) + (8 + h[0]) mu - 9 mu^2, so the row is 100(1-h[0]) r + 10(8+h[0]) T_11 - 9P_11 - R_11. QED

**G 145** (48 blocks: for each h the two cases). With x = (g_i, B g_i, C g_i, C B g_i, B C g_i)

    first case (5 x 5):   10 << (aa - 10 bb p_i) Gram( (A - Psi) x_a ) >>_h,
    second case (4 x 4, without g_i):     << (aa - 10 bb p_i) Gram( (1 - A) x_a ) >>_h.

*Proof.* The weights are nonnegative by (F9). *Entries.* <<<x_a|A|x_b>>>_h and <<<x_a|x_b>>>_h are the averages of <g_i|word|g_i> for words in A, B, C, <x_a|psi> = sqrt(p_i), and sqrt(p_i) x = (W_0, W_3, W_4, W_7, W_8).
So 100<<p_i Gram((A-Psi)x)>> = 10A - P and 10<<p_i Gram((1-A)x)>> = T - A on these indices. QED

**Special cases.** *h = rev h:* the average contains both orders (A,B,C), (A,C,B) of each event, the exchange of B and C maps the block to itself, only X = B is kept and the second summand of each sum over h <= rev h is dropped,
so nothing is counted twice. *A single neighbour y in B:* n = f_y, B f_i = g_y <g_y|f_i>, Delta = delta_y and (F7) is ||S g_y||^2 = delta_y. The first term of I 131 vanishes, 1 - h[0] = 0.
*All neighbours:* h[0] <= 9, and an empty sum would do no harm. *Pairs without a common neighbour* have the factor k = 0 in B, C, a, b, c and in the fourth row of E 49, also in G 64 and G 54.
*Clipped numbers* occur only in kappa, where they add orthogonal vectors s. *Empty classes* give zero rows. The same event j is counted once in s_kappa and the pair average has the weight nine.

## 5. The two spectral facts

**Theorem.** Let W be a finite-dimensional real or complex Hilbert space, P_1, P_2, P_3 projections of rank nine whose ranges span W, and Re tr P_1 P_2 P_3 = -1. Put Phi = P_1 + P_2 + P_3. Then

    (i) tr Phi^2 <= 165/4,        (ii) every eigenvalue of Phi is smaller than 41/20.

**Application.** For a realization with three contexts of ten events let W be the orthogonal complement of psi in the span of the events and P_1, P_2, P_3 = A - Psi, B - Psi, C - Psi on W. The rank is nine as psi lies in each context.
tr(ABC) is the sum of <g_a|g_b><g_b|g_c><g_c|g_a>, each term vanishes as there is no triangle, and psi contributes 1 to it. So tr P_1 P_2 P_3 = -1. The F of the setting is 3 on psi, Phi on W and 0 outside the span.
Hence *F <= 41/20 on the complement of psi*. Moreover sum_{ordered pairs i,j} |<g_i|g_j>|^2 = tr F^2 - 30 = 9 + tr Phi^2 - 30, so *Q <= 81/4*.
Nothing else is used: no lower bound on the dimension, no condition that two contexts meet only in psi, no degrees.

**Step 0. Traces and dimension.** Put S = 2Phi - 3 on W. All eigenvalues s of S are > -3, because Phi is positive definite on the span of the ranges.
tr Phi = 27. With T = sum of tr P_i P_j over the three pairs, tr Phi^2 = 27 + 2T and tr Phi^3 = 27 + 6T - 6 (of the 27 words 3 have one letter, 18 have two, 6 have three). So tr Phi(Phi-1)(Phi-2) = -6, and with Phi = (S+3)/2

    sum p(s) = 6,       p(s) = s^2 (s+3) >= 0.                                                                               (4)

*Lemma (dimension).* 8 Re tr P_1 P_2 P_3 >= 27 - 2 dim W. So dim W = 18 + q with an integer q >= 0, and tr S = 54 - 3(18+q) = -3q.
Proof: let X = 4(P_2 P_3 + P_3 P_2) - 1. Then 8 Re tr P_1 P_2 P_3 - 9 = tr P_1 X is at least the sum of the negative eigenvalues of X. Split W into the joint invariant subspaces of P_2, P_3 of dimension one and two. On a line
where they are b, c in {0,1} the eigenvalue is 8bc - 1 and its negative part is >= b + c - 2. On a plane both have rank one with a cosine t in (0,1). The eigenvalues are 4t^2 + 4t - 1 and 4t^2 - 4t - 1 = 4(t-1/2)^2 - 2, their
sum is 8t^2 - 2, so the negative parts sum to at least -2 = 1 + 1 - 4. Adding up, the negative eigenvalues sum to at least 9 + 9 - 2 dim W. QED

**Step 1. Three nine-dimensional subspaces of an 18-dimensional space.** *Lemma (comparison).* Let s_1 <= ... <= s_18 be the eigenvalues of S' = 2(P_1+P_2+P_3) - 3 for projections of rank nine in dimension 18. For k = 1, 2

    -(s_1 + ... + s_k) <= sum of the 3k largest eigenvalues,           and      s_18 <= -(s_1 + s_2 + s_3).

Proof: both sides are continuous and triples with pairwise complementary ranges X_1, X_2, X_3 are dense (add t times a fixed complementary triple to bases, determinants are nonzero polynomials in t). So assume this. Then X_3 is the graph
{x + Lx} of an isomorphism L from X_1 to X_2. Let D be the span of the k lowest eigenvectors. The components of D in X_1 and those in X_2, pulled back by L, span at most 2k dimensions; take a subspace M of X_1 of dimension 2k that contains them and
V = M + L M. Then D lies in V, dim V = 4k, and V meets each of X_1, X_2, X_3 in dimension at least 2k (in M, LM, {x + Lx}). So tr P_V P_{X_i} >= 2k and tr P_V S' >= 2*3*2k - 3*4k = 0. The part of V orthogonal to D has dimension 3k,
and the trace of S' on it is at least -(s_1+...+s_k) and at most the sum of the 3k largest eigenvalues. The orthogonal complements of X_1, X_2, X_3 are again pairwise complementary of dimension nine and belong to -S'. The case k = 1 for them is the second claim. QED

**Step 2. Comparison in dimension 18 + q.** Call the q lowest eigenvalues of S (with multiplicity) *marked* and put e = sum_{marked} (3 + s) >= 0. The 18 *unmarked* ones x_1 <= ... <= x_18 have the sum -3q - (e - 3q) = -e. Then

    (C1) if x_1 = -a then the three largest of the numbers max(x_j,0) have a sum >= a - e;
    (C2) if x_1 + x_2 = -a then the six largest of the numbers max(x_j,0) have a sum >= a - e;
    (C3) x_18 <= -(x_1 + x_2 + x_3).

Proof: compress P_1, P_2, P_3 to the span W' of the unmarked eigenvectors. The compressions are positive contractions of rank at most nine, hence at most projections of rank nine in W'. The operator S' of these projections has trace 0 and
is >= the restriction of S. So its ordered eigenvalues are x_j + y_j with y_j >= 0 and sum y_j = e. Step 1 gives a - (y_1 or y_1 + y_2) <= sum of 3k terms x_j + y_j over the top positions, which are different from the lowest k positions, so
a <= e + sum of the 3k largest max(x_j,0). Also x_18 <= x_18 + y_18 <= -(x_1+y_1+x_2+y_2+x_3+y_3) <= -(x_1+x_2+x_3). QED

If e > 0, then x_1 < 0. Marked eigenvalues are <= x_1, and each of them is <= e - 3.

**Step 3. Every unmarked eigenvalue is >= -3/2.** Suppose x_1 = -a with a >= 3/2. By convexity of p on s >= 0 and (C1) the three largest unmarked positive parts contribute at least 3p(u/3) = u^2 + u^3/9 to (4), u = max(a-e,0). A marked
eigenvalue s = -x has x >= max(a, 3-e) and contributes x^2 (3+s). So (4) gives

    6 >= f(a,e) = (3-a)a^2 + e max(a,3-e)^2 + u^2 + u^3/9,       3/2 <= a < 3.

If e >= a, then f >= 3a^2 > 6. Let e < a. For a >= 3-e the derivative of f in a is (8/3)a(3-a) + (4a/3-2)e + e^2/3 >= 0. For a <= 3-e it is 6a - 3a^2 + 2u + u^2/3, a concave function of a. If e <= 3/2, its values at the ends 3/2 and 3-e of the interval are
9/4 + 2u + u^2/3 > 0 and e(4 - 5e/3) >= 0, so f(a,e) >= f(3/2,e) = 6 + e(21/4 - 9e/2 + 8e^2/9), and the bracket decreases on [0,3/2] to the value 1/2. If e > 3/2, then a > e > 3-e and f(a,e) >= f(e,e) = 3e^2 > 6.
So a > 3/2 is impossible (for e = 0: f(a,0) = 4a^2 - 8a^3/9 increases on [0,3] and is 6 at 3/2). QED

**Step 4. x_1 + x_2 >= -2.** Suppose x_1 + x_2 = -a with a > 2. By step 3 both magnitudes are <= 3/2, so both are > 1/2 and the larger one is > 1. p(-x) = 3x^2 - x^3 increases on [0,2] and p(-x) + p(-(2-x)) = 4, so the two contribute more than 4. A marked
eigenvalue has a magnitude >= max(1, 3-e). The six largest positive parts contribute at least 6p(u/6) >= u^2/2 with u = max(2-e, 0) by (C2). So 6 > 4 + e max(1,3-e)^2 + u^2/2. For e >= 2 the right side is at least 6. For e < 2 it is
6 + e(2-e)(7/2-e) >= 6. Contradiction. QED

**Step 5. Proof of (i).** Let h(s) = s^2(s+1) = p(s) - 2s^2 and m_2 = tr S^2 - 9q. By (4)

    6 - 2m_2 = sum_{marked} (h(s) + 18) + sum_{unmarked} h(s),        h(s) + 18 = (s+3)(s^2 - 2s + 6).

If all unmarked eigenvalues are >= -1, their h is >= 0. Marked eigenvalues are <= 0, so s^2 - 2s + 6 >= 6 and the right side is at least 6e.
Otherwise x_1 = -a with 1 < a <= 3/2 (step 3), and all other unmarked ones are > -1 (step 4). Marked eigenvalues are < -1, where s^2 - 2s + 6 >= 9. By (C1) and convexity of h on s >= 0 the right side is at least
9e - a^2(a-1) + g(u) with g(u) = 3h(u/3) = u^2/3 + u^3/9 and u = max(a-e,0). As g' <= 7/4 on [0,3/2], g(u) >= g(a) - 7e/4, and g(a) - a^2(a-1) = (4/9)a^2(3-2a) >= 0. So the right side is at least 29e/4 >= 6e.
In both cases m_2 <= 3 - 3e. Since tr Phi^2 = (tr S^2 + 6 tr S + 9 dim W)/4 = (m_2 + 162)/4, this is tr Phi^2 <= 165/4 - 3e/4. QED

**Step 6. Proof of (ii).** Let b be the largest eigenvalue of S. If b <= 0 there is nothing to prove. By (4) p(b) <= 6 < p(6/5) = 756/125, so b < 6/5. Put t = -b/3 > -2/5. Then

    p(x) - p(t) - p'(t)(x-t) = (x-t)^2 (x + 2t + 3) >= 0     for x >= -3/2,

which holds for x_1, x_2, x_3 by step 3. As p'(t) = 3t(t+2) < 0 and x_1+x_2+x_3 <= 3t by (C3), p(x_1)+p(x_2)+p(x_3) >= 3p(t). So 6 >= p(b) + 3p(-b/3) = 4b^2 + 8b^3/9. The right side increases with b and is 6776/1125 > 6 at b = 11/10. Hence b < 11/10 and
the eigenvalue (3+b)/2 of Phi is smaller than 41/20. QED

*Remarks.* The eigenvalues -3/2, 1/2, 1/2, 1/2, 0, ..., 0 of S satisfy all conditions used, with equality in (i). The argument gives (ii) with 2.049039 in place of 41/20. Numerically there are three subspaces that come as close to both values as the
accuracy allows, so the hypotheses of the theorem do not give much better bounds. If the span of the events has a dimension larger than 19, then e > 0 and Q < 81/4.

**Comparison with the notes.** Theorem 3.48a and Corollary 3.48b of note 94, section 1 and Corollary 3.48h of note 101 and the first paragraph of the proof of Proposition 3.48n in note 106 are correct as written. The hypothesis
"any two complementary" of note 94 is satisfied in dimension 19 by results quoted there, and it is not needed by the density argument in step 1. Theorem 3.48f (note 100) and sections 2-4 of note 101 concern the bound on D and are not used for Q or F.
Lemma 1.4 and Corollary 1.5 enter only through dim W >= 18 and are proved in step 0.

## 6. How it was confirmed

The scripts are in search/minimality_work/round10/elementary/review/incidence/. They use the authors' files only through bench.py (stored rows, values of the variables by definition). All run without arguments or with those given here.

| script | what it does | result |
|---|---|---|
| witness.py | computes the vectors and sums of sections 3 and 4 directly from the 30 x 30 matrix of products, for all orders and events, and compares with every row (equations: also each side separately) | 81 configurations, 50 of them with a single-neighbour event, 42 of the 44 ordered classes; no failure in the 351 rows and blocks |
| shapes.py SEED | every one of the 13,406 ordered pair types of the model gets random local data, also types never met in a graph; all 351 rows and blocks are assembled a second time from the formulas of sections 2-4 | seeds 1, 2, 3: largest deviation 6e-11 at values up to 6e5. All 74,511 variables of these rows have values above 4e-9 in magnitude, so a change of any one coefficient by 1 would show |
| columns.py | meaning of the 3,573 columns s_kappa of the 24 blocks G 102, from the names of the variables | no contradiction |
| walk.py | graphs containing prescribed degree classes, for witness.py | 23 of the 24 classes |
| spectral_exact.py | the 30 algebraic steps of section 5 in rational arithmetic | all hold |
| spectral_num.py | numerical control of steps 0-2 on 15,000 triples, and maximization of Q and of the largest eigenvalue for dimensions 19, 20, 21, 23, real and complex | maxima 20.25000 and 2.049038 |
| positive.py | (F6), (1), and the inequalities behind I 58, G 124, G 130, I 131 on genuine paradoxes: H33 and 40 random splittings of its events (the trace of S^2 on a context is its size minus 9) | all hold, equality occurs |
| caps.py | the caps of (F9) in exact arithmetic | agree |

Largest deviation |row - witness| in the direct comparison, and the size of the values:

| line | rows | nonzero | largest value | largest deviation |
|---|---|---|---|---|
| E incidence.py 55 | 44 | 42 | 0.373 | 2e-16 |
| I incidence.py 58 | 44 | 42 | 39.6 | 1e-13 |
| G incidence.py 64 | 1 | 1 | 13.5 | 7e-15 |
| G incidence.py 72 | 2 | 2 | 14.8 | 8e-15 |
| G incidence.py 79 | 1 | 1 | 48.1 | 2e-13 |
| E incidence_projection.py 48 | 2 | 2 | 0.177 | 6e-17 |
| E incidence_projection.py 49 | 4 | 4 | 4.33 | 1e-13 |
| G incidence_projection.py 54 | 1 | 1 | 889 | 5e-13 |
| G incidence_projection.py 102 | 24 | 23 | 2.33 | 3e-15 |
| G incidence_projection.py 103 | 24 | 23 | 7.39 | 1e-14 |
| G incidence_projection.py 104 | 24 | 23 | 0.768 | 1e-15 |
| G incidence_projection.py 124 | 44 | 42 | 12.2 | 9e-14 |
| G incidence_projection.py 130 | 44 | 42 | 1.33e+03 | 1e-11 |
| I incidence_projection.py 131 | 44 | 42 | 27.2 | 9e-14 |
| G incidence_projection.py 145 | 48 | 46 | 264 | 3e-13 |

The class (1,2) (rows with h = (1,2) or (2,1)) is the only one that never occurred with a nonzero value in a graph. It cannot occur in a realization: let x in A have the single neighbour y in B and the neighbours z1, z2 in C. By maximality
(fact 7) each other z in C has a common neighbour with x in B, so y is adjacent to it, and y is adjacent to neither z1 nor z2. Hence every neighbour x' of y in A has its neighbours in C among z1, z2. By strict expansion (fact 6) two events of A have at
least three neighbours in C, so x is the only neighbour of y in A. Then A f_y and B f_x show p_x = <f_y|f_x> = p_y and f_x = f_y, so any event z in C not orthogonal to x forms a triangle with x and y. The rows of this class are zero for a realization, and
shapes.py shows that they have the same form as the others.

## 7. Remarks and what is not proved here

* Rows hold for a realization if every pair of its events has one of the pair types of the model. That is the claim of facts 2, 4, 6, 7 and another part of the review.
* Of section B only facts 4 and 5 are taken as given, and only through the caps in G 130 and G 145. Fact 1 is (F6). Fact 8 is not used in these two files. In all lines the contexts have exactly ten events: this enters by sum_B delta = 1 in
  I 58, G 124 and I 131, by <<p_i>> = 1/10 in G 79, and by the weights 9 and 10 of the partners.
* The stored rows were taken from bench.py. That they are the rows of the certificates was not checked here.
* A weakness, not an error: G 64 follows from G 54 (add the rows and columns of V and z), and the rows with X = C are the rows with X = B of the class rev h.
* look.py, look2.py, names.py, hits.py, diag.py, gen.py and graphs_own_1.pkl are left from the exploration and are not needed.
