# Coupling the dimension bound to weighted two-root moments

This note gives necessary conditions on **one joint distribution of
the two roots**, with the same unknown support as in the averaged
projection tests. It does not assert infeasibility.

**Proposition 3.48d (overlap and deficit products).** In a positive
(10,10,10) realization one may extend the two-root moments by two
nonnegative real variables per unoriented edge profile satisfying
(1)–(5) below. In dimension 19 the same variables also satisfy (6).
The argument works over ℝ and ℂ, including on any triangle-free extension
of the support. All quantities are linear in the moments, except for
positive semidefinite constraints of order two.

## 1. Edge moments

As in the exchangeable model, randomly rename the three contexts and
uniformly and independently label events within each context. Write
t_i = 10 p_i and δ_i = 1 − 9 p_i. For an edge i in A to j in B
record d, the degrees of i towards B and C, and h, those of j towards
A and C. These determine the edge profile because the common C count
is zero. Choose i,j uniformly in A,B. In this section brackets include
the indicator of this edge profile, with **no** division by its frequency.

Choose phases so ⟨ψ,g_i⟩ = √p_i and put Z = ⟨g_i,g_j⟩. The existing
moments are

    r = [1],   t = [t_i],   v = [t_j],   x = [√(t_i t_j) Re Z],
    e = [t_i |Z|²],        f = [t_j |Z|²].

Here f is the reverse orientation's e. Introduce

    z = [|Z|²],           u = [t_i t_j].

Both agree with their reversed copies. Let a = cap(d), b = cap(h)
be upper bounds on t_i,t_j. Then

    e ≤ a z,   f ≤ b z,   u ≤ a v,   u ≤ b t,
    u − a v − b t + ab r ≥ 0,          [ z  x ] ⪰ 0.                   (1)
                                       [ x  u ]

The scalar inequalities follow from the caps, including the product
(a−t_i)(b−t_j) ≥ 0. The matrix follows from Cauchy–Schwarz.

The caps on **10 p** used here are 2/5 if either degree is one by
[Proposition 3.83](13-pair-reduction.md), 5/9 for (2,7) up to
reflection by [note 71](71-unique-seven.md), and 10/9 by Lemma 1.1
unless the smaller degree is two. For (2,2), (2,3) and the remaining
degree-two cases use respectively 25/27, 40/39 and 28/27. Indeed for
neighbourhood masses α,β in the two opposite contexts, the corresponding
two sums of event vectors and their complement in ψ are orthogonal,
with squared norms α,β,1−α−β. Their inner products with g_i are
√p_i, √p_i, −√p_i. Thus

    1/p_i ≥ 1/α + 1/β + 1/(1−α−β).

For (2,2) and (2,3) the minimum is at α = 2/9 and β = 2/9 or 3/9,
respectively. Both partial derivatives are nonpositive throughout
the corresponding rectangle. In general with α ≤ 2/9 the right side
is at least 1/α + 4/(1−α) ≥ 135/14.

## 2. Aggregating by one endpoint

Now brackets include just the indicator that i has ordered degree d.
Let R_d = [1], T_d = [t_i] and

    Q_d = [∑_{j∈B} |⟨g_i,g_j⟩|²],       Y_d = [∑_{j∈B, j∼i} t_i t_j],
    W_d = [∑_{j∈B} t_i |⟨g_i,g_j⟩|²],   D_d = [∑_{j∈B, j∼i} δ_i δ_j].

These are ten times the sums over h in (1) of z,u,e and
r−(9/10)(t+v)+(81/100)u respectively. Deficits are nonnegative and
sum to one per context, so

    D_d ≤ R_d − (9/10) T_d.                                               (2)

Write Q, Y and W for the sums of Q_d, Y_d and W_d with their reflected
copies, respectively. By symmetry this adds the contributions of C
at the **same** root, also when the two degrees coincide. Then

    a (R_d − Q) ≥ T_d − W,           [ R_d−Q       T_d  ] ⪰ 0.            (3)
                                     [   T_d    10T_d−Y ]

Indeed, for each root let q be the sum of its squared overlaps with
its neighbours in B and C, and m their total probability. These
neighbours form an orthonormal family. The projection of ψ onto
their span has squared norm m and inner product 2√p_i with g_i.
The two residual vectors therefore have squared norms 1−q and 1−m
and inner product −√p_i. In particular

    q ≤ 1,           (1−q)(1−m) ≥ p_i.                                  (4)

Average (a−t_i)(1−q) ≥ 0 and the positive semidefinite matrix with
diagonal entries 1−q, 10t_i(1−m) and off-diagonal entry t_i. This gives
(3), with no division by a potentially zero profile weight.

Independently draw one event from each context with probabilities δ_i.
They induce at most two edges, so the sum of δ_i δ_j over **directed**
edges is at most four. Each of six ordered context pairs has the same
mean and each has ten possible first roots. Consequently

    15 ∑_d D_d ≤ 1.                                                       (5)

## 3. Dimension nineteen

The sum over directed edges of |⟨g_i,g_j⟩|² equals tr F² − 30, which
is 39/2 + tr E² in dimension 19. By [Corollary 3.48b](94-dimension-spectral.md),

    2229/112 ≤ 60 ∑_d Q_d ≤ 81/4.                                        (6)

Here we use the exact lower bound 45/112 on tr E². The factor 60
comes from the same sampling convention as in (5). ∎

The [integer model](../search/degree30/d19.py) stores z and **u/2**,
both at most one, and multiplies D_d by 100. It adds 534 variables,
1,346 linear inequalities and 282 two-by-two positive semidefinite
blocks on the strong profile list. Calling `apply(s, dimension19=False)`
omits only (6).

## 4. Optional second-moment strengthening

The [variance cuts](../search/degree30/variance19.py) can follow the
edge model with or without (6). Introduce H = [t_i²] for each degree
up to reflection. This is bounded by a T_d and is stored divided by
two, so every variable is at most one.

At root i use three orthogonal subspaces given by the B-neighbours,
C-neighbours and the orthogonal complement of their combined span.
For each sector write m for ten times the projected squared norm of
ψ and q for the projected squared norm of g_i. Their projected inner
product is ±√p_i, so m q ≥ t_i. Let L bound m from above. For the
first two sectors use 10/9 times the respective degree. For the last
use (10/9)(11−d₁−d₂), since each neighbourhood's mass is at least
its degree minus one in units of 1/9.

Use R = R_d, T = T_d and abbreviate V = [m], Y = [t_i m], Q = [q],
W = [t_i q] for this sector alone. For B these are the total scaled
neighbour mass and Y_d, Q_d, W_d above. For C use the reflected degree.
For the complement subtract the first two sectors from 10R, 10T, R, T.
Then

    a (LQ−T) ≥ LW−H,
          ⎡ LW−H   LT−Y  0  0 ⎤
          ⎢ LT−Y   LV    Y  V ⎥ ⪰ 0.                                    (7)
          ⎢  0      Y    H  T ⎥
          ⎣  0      V    T  R ⎦

The first follows from (a−t_i)(Lq−t_i) ≥ 0. For the second, average
(L−m) times the positive semidefinite matrix with diagonal t_i q,m
and off-diagonal t_i, placed on the first two coordinates. Add
the averaged outer product of (0,m,t_i,1) and the top-left entry
[t_i(m q−t_i)] ≥ 0. This gives exactly (7).

Finally the matrix with top left entry H, first row continuing with
the three W entries, and diagonal lower block of the three Q entries
is positive semidefinite. It is the average of the sum over sectors
s of q_s times the outer product of (t_i,e_s), with e_s the respective
coordinate vector. This uses ∑ q_s = 1. The strengthening adds only
15 variables, 57 scalar inequalities and 57 blocks of order four on
the same list.

## 5. Optional spectral test without new variables

The [weighted spectral test](../search/degree30/spectral.py) is
independent of (1)–(7). Put K = 21/10 in any dimension, or K = 41/20
in dimension nineteen. In both cases F ≤ K I + (3−K) ψψ†. The first
bound follows directly from the trace identity since
(21/10)(21/10−3/2)² > 3/4, the second from Corollary 3.48b.

For one fixed root set f_j = √p_j g_j for every event and form the
three columns U = (f_i, Π_B f_i, Π_C f_i). Use ten times the real
inner product. Write t = 10p_i, u = 10‖Π_B f_i‖², v = 10‖Π_C f_i‖².
By triangle-freeness the last two columns are orthogonal. Their Gram
and the known parts of the B,C projections are

         ⎡ t  u  v ⎤              ⎡ u+v  u  v ⎤
    G =  ⎢ u  u  0 ⎥,        P =  ⎢ u    u  0 ⎥.
         ⎣ v  0  v ⎦              ⎣ v    0  v ⎦

Indeed the B-projections of the first two columns are both Π_B f_i.
The B-projection of the third is orthogonal to them. Interchanging
B,C gives the other term.

Start a block with K G + (3−K)c t J − P, where J is all ones and
c ≥ p_i. This replaces the exact state contribution (3−K)p_i t J
by an upper bound. The code uses c = 1/25 at a leaf, 5/54 for (2,2),
14/135 on other degree-two rows and 1/9 otherwise. Append orthogonal
diagonal entries 10p_j with the following columns, where (x,y) means
10 Re ⟨x,y⟩.

* For i itself use (t,u,v).
* For every other A event j use (0,(Π_B f_i,f_j),(Π_C f_i,f_j)).
* For j in B use (0,0,(Π_C f_i,f_j)).
* For j in C use (0,(Π_B f_i,f_j),0).

The resulting block is positive semidefinite. Taking the Schur
complement subtracts the A projection and the missing B,C projection
terms, giving the compressed spectral inequality, with a possible
positive semidefinite remainder from passing to real parts. This
argument applies to complex rays as well.

Group columns by context and the counts of common neighbours in each
unused context, summing the columns and their associated diagonals
by congruence. Drop identically zero columns. Average at fixed degree,
using nine times the pair averages for other A events and ten times
for B,C. All entries now use only the existing two-root moments.

## 6. Optional tighter caps and edge slopes

The keyword `enhanced=True` in the frame and variance models replaces
some caps in §1. The sector upper bound on p is the concave function

    G(α,β) = min_{x+y+z=1} α x² + β y² + (1−α−β) z².

Indeed the optimum has (x,y,z) proportional to the reciprocals of
the three coefficients. At any positive triple (α₀,β₀,γ₀) of sum one,
use this optimizing choice as a fixed linear upper bound elsewhere.
Its slopes in α,β are G₀² times α₀⁻²−γ₀⁻² and β₀⁻²−γ₀⁻².

Order the degrees so d₁ ≤ d₂. Use the caps
(d_j−1)/9 ≤ m_j ≤ d_j/9 on the two neighbourhood masses. The table
gives the point at which to take the linear bound, in units of 1/9,
and the resulting cap on **10 p**. The first three rows reproduce
earlier caps.

| Degrees | 9(α₀,β₀,γ₀) | Cap on 10 p | Slope in first coordinate |
|---|---|---|---|
| (2,2) | (2,2,5) | 25/27 | 7/48 |
| (2,3) | (2,3,4) | 40/39 | 27/169 |
| (2,4) | (2,7/2,7/2) | 28/27 | 11/75 |
| (2,5) | (2,4,3) | 40/39 | 20/169 |
| (3,5) | (5/2,4,5/2) | 200/189 | 0 |
| (4,5) | (3,4,2) | 40/39 | −20/169 |
| (2,6) or (3,6) | (2,5,2) | 25/27 | 0 |

Each positive slope occurs at an upper endpoint, each negative slope
at a lower endpoint. This proves the caps. For the first four rows,
if j is a neighbour on the side of degree two then
α ≤ 2/9 − (1/9−p_j). Thus with slope k from the last column,

    t_i ≤ a − k (10/9−t_j),    so    e ≤ a z − k ((10/9)z−f).            (8)

The second inequality follows by multiplying by the squared overlap
and averaging with the edge profile indicator. It can be applied in
either orientation meeting the degree condition, with no new variables.

## 7. Exact checks


Run `python -S search/degree30/audit_frame.py` with assertions enabled.
The checker evaluates the eight degree tangents by rational arithmetic
and extracts all four edge slopes from the actual inequalities generated
by `d19.py`. On H33 it checks the edge Gram, residual and three-sector
inequalities and the spectral Schur complement at all 33 roots and
192 directed edges. It verifies the bound F ≤ 2I + ψψ† directly on
the spanning H33 vectors, uses c = p_i, and uses the universal cap
10 for the scaled complementary mass. This is a pointwise test.
It does not impose (10,10,10) deficit sums or dimension 19 on H33
and does not test the profile averaging.
