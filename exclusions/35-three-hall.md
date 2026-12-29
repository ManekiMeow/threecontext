# Strict Hall expansion for three and seven rows

**Theorem 3.93n.** Between any two positive ten-event contexts B,C
of a three-context GHZ realization, every three rows have at least
four neighbours. Equivalently, neither orientation of a 3 × 7 zero
rectangle is possible. By transposition every seven rows see at
least eight columns. This holds over ℝ and ℂ in any dimension,
with arbitrary third context A, and also after adding allowed edges.

Work in the actual support, since adding edges can only increase
the neighbourhoods. As in [Theorem 3.93k](32-middle-hall.md) use
state-weighted vectors f_i, inner product [v,w] = 9 Re ⟨v,w⟩,
|v|² = [v,v], and t_i = |f_i|² = 9p_i ≤ 1. Assume three rows
of C see at most three columns of B.

## 1. Reduction to the six-cycle

Write E for the three rows, V for their three possible columns and
e,v for their respective masses in units of 1/9. Thus 2 ≤ e ≤ v ≤ 3
by the cap on the seven remaining rows and the state sum.
Apply (3) of [the middle Hall proof](32-middle-hall.md) to the
complementary seven rows and their seven columns, with a=3/2.
The minimum κ=1/84 occurs at degree three. Since 9−v ≥ 6, taking
the tangent at 27/2 yields

    0 ≤ 81/4 + e − v − (9−v)/84 − (18−e−v)²/9
      ≤ 4e + 2v − 27/2 − 1/14,

so 2e+v ≥ 95/14. For the three rows themselves choose a=3/4 in
the same estimate, retaining the individual degree charges. Since
e+v ≥ 9/2 by e ≤ v,

    ∑_{i in E} κ_{k_i} t_i ≤ 81/16 − (e+v)/2 − (e+v)²/9 ≤ 9/16,
    κ_1=25/48,  κ_2=1/24,  κ_3=9/16.

By [Theorem 3.93l](33-two-hall.md), any pair of rows covers all
three columns. At most one row is full. Indeed two full rows
could be merged by adding their vectors, as in
[Proposition 3.14](04-support-structure.md). Their identical
B-neighbourhoods prevent any new triangle. This would give a
nine-event context with a ten-event partner, contrary to
[Theorem 1.2](01-basic-bounds.md). A singleton therefore forces
the two other rows to have degrees two and three, since both must
contain the two columns missed by the singleton. But one row of
each degree gives a total charge strictly
greater than 25/48+1/24=9/16 since e≥2,
each t_i ≤ 1, and the most costly row has positive mass.

Suppose there is a full row with vector x and mass r. Both other
rows have degree two, so r ≥ e−28/15. To see the cap 14/15 on each,
take a degree-two row y and split ψ into the sum over its
B-neighbours, the sum over its A-neighbours, and the residual.
These are orthogonal by triangle freedom. Their inner products
with f_y are t_y,t_y,−t_y. The first squared norm w is at most 2.
Bessel therefore gives 1/t_y ≥ 1/w + 4/(9−w) ≥ 15/14.

Write
X=∑_{i in E} f_i, Y=∑_{i in V} f_i, P for projection onto the third
context, c=[PX,PY]. The full row gives [Px,PY]=0 and [x,X−Y]=0.
Applying polarization to X+x/2 and Y gives

    4c ≥ (e+v+r/2)²/9 − (v−e) − r/4 ≥ 2e + r/4 − 9/4,

using z²/9 ≥ z−9/4. For the reflected column vectors V_i of the
middle Hall proof, set Z_i=V_i−((2/3)ψ+(5/6)X)/3. Then

    r/4 ≤ 3 ∑_{i in V}|Z_i|² = 4 + 5e/36 − v − (10/3)c.

Indeed ∑[Z_i,x]=r−(3/2)r=−r/2 gives the inequality by Cauchy,
and the equality follows by expanding the squares. Combining,

    0 ≤ 47/8 − 55e/36 − v − 11r/24
      ≤ 47/8 + 77/90 − (2e+v) + e/72
      ≤ 47/8 + 77/90 − 95/14 + 3/72 = −17/1260.

Thus all rows have degree two, and each misses a different column.
This is the six-cycle.

## 2. A fourth row

For any m rows of C with sum R, the reflected vectors give

    m |R|² ≥ |2(P+Π_B)R−R|² = |R|² + 8[PR,Π_B R].                (1)

This follows by Cauchy applied to the sum of m vectors of squared
norms t_i. It also covers the case when there are no edges from
the seven outside rows to V. In that case [X,Y]=e=v, so X=Y.
Apply (1) with R=X and m=3. Since Π_B X=X,

    2e ≥ 8|PX|² ≥ 8e²/9,

contrary to 3e=2e+v ≥ 95/14. Thus there is a fourth row z meeting V.

Label the three rows 0,1,2 and the three columns 3,4,5 so that
the missing edges are (i,i+3) for i=0,1,2. Call z row 6.
Relabelling the matched pairs leaves only two cases to consider.

* Row 6 meets only column 3 among the three.
* Row 6 meets columns 3 and 4. We need no condition at column 5.

Write I={0,1,2,6} and R=ψ−∑_{i in I} f_i for the sum of the six
remaining rows. Below we prove 8[PR,Π_B R] > 5|R|² in both cases,
contradicting (1).

## 3. Two integer matrices

Put P_i=P f_i for every event. Put T_i=Π_B f_i on rows and
T_i=Π_C f_i on columns. Let G be the real Gram matrix for

    ψ, (f_i,P_i,T_i)_{i=0,…,6}.

In the two cases respectively the [certificate](../search/degree30/three_hall.json)
gives a positive definite integer matrix M of order 22 by its
lower triangle, together with a positive scale L and three weights b.
The following is an identity of linear forms on the allowed Gram entries.

    tr(MG) + ∑_{i=0}^2 b_i (t_i − ∑_{j=3}^5 [f_i,f_j])
        = L (8[PR,Π_B R] − 5|R|²).

| Contacts required | L | b | det M |
|---|---:|---|---:|
| Only 3 | 314 | (−3480,−3322,−3322) | 153917574921773255487664718491801024 |
| At least 3 and 4 | 58 | (−596,−596,−612) | 21684496765272350977178653410891 |

To verify the identity, the state pairs to t_i with all three
vectors of i. Use [f_i,P_j]=[P_i,P_j] and [P_i,T_i]=0.
On the same side [f_i,T_j]=[T_i,T_j]. Across sides
[f_i,T_j]=[f_i,f_j], with [f_i,f_j]=0 on missing edges and
[P_i,P_j]=0 on required edges. These projection identities hold
also for complex rays. Expand the parenthesis on the right as

    3|ψ|² − 11 ∑_{i in I} t_i + 8 ∑_{i,j in I, i≠j} [P_i,T_j].

The three weighted terms on the left vanish by confinement.
Since G is positive semidefinite and nonzero, tr(MG)>0, as required. ∎

Run `python -S search/degree30/verify_three_hall.py` to check all
44 leading principal minors and all coefficient identities by
integer arithmetic.

Combining [3.93k](32-middle-hall.md), [3.93l](33-two-hall.md)
and 3.93n, the only possible tight proper nonempty Hall sets
between two ten-event contexts have size one or nine. Either
would require a single neighbour in one of the two directions.
