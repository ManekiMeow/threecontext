# A (6,4) event forces a side degree of at most two

**Theorem 3.93i (local obstruction).** Suppose x in context A
of a (10,10,10) realization has six neighbours in B and four in C.
Let D be the four C-neighbours and U the four B-nonneighbours.
At least one of the following must occur.

* Some member of D has at most two neighbours in B.
* Some member of D or U has at most two neighbours in A.

In particular no (6,4) event is possible if all side degrees are at
least three. This holds over both fields and in every dimension.
Use the support or any triangle-free tripartite supergraph on the
given contexts throughout.

## 1. A four-by-four configuration

Suppose neither conclusion holds. Every D-row in B is confined
to U and sees at least three members. The four-row argument of
[Theorem 3.93g](28-six-neighbours.md) now applies. Indeed the rows
are distinct by Proposition 3.14 and the bound there for m=4, h=3
excludes a full row, with no degree assumption on any other rows.
Thus D and U induce K₄,₄ with a matching removed.
Write the missing pairs as (Dᵢ,Uᵢ). Each Dᵢ sees only members of
U in B. Partition A as follows.

* P consists of rows seeing no U, including x.
* Q consists of rows seeing U but no D.
* R consists of rows seeing both. Each such row sees exactly one Dᵢ
  and exactly the corresponding Uᵢ among these eight events.

Use fᵥ = √pᵥ gᵥ with the usual phases, and scale real inner products by
nine, writing [v,w] = 9 Re ⟨v,w⟩ and |v|² = [v,v]. Thus each context
sums to ψ and tᵥ = |fᵥ|² = [ψ,fᵥ] ≤ 1. Write S_H for the sum of fᵥ in
H and Π_H for orthogonal projection onto their span, taking real parts
only after projection. Put d = |S_D|² and u = |S_U|². The six remaining
events in C give **d ≥ 3**. Also d,u ≤ 4 and [S_D,S_U] = d.

## 2. Small Gram matrices

Define variables by the following Gram matrices, projecting every
listed vector onto the indicated span. Write (i,j,k) for the symmetric
matrix with rows (i,j) and (j,k).

    R₀ = Gram on R of (ψ,S_D,S_U) = [[r,w,z],[w,a,c],[z,c,b]]
    P₀ = Gram on P of (ψ,S_D)     = (p,d−w,h)
    Q₀ = Gram on Q of (ψ,S_U)     = (q,u−z,j),     q=9−p−r.

These forms follow since ψ belongs to the span of A, Π_P S_U=0 and
Π_Q S_D=0. Projecting S_D,S_U onto the orthogonal complement of A gives

    M = (d−a−h,d−c,u−b−j) ≥ 0.

There is also a constraint from differences within D and U,

    T = (3d−3a,d+3c,3u−3b) ≥ 0.

Indeed let vᵢ and vᵢ′ be f_{Dᵢ} and f_{Uᵢ} projected off A, respectively.
Their summed cross term is −c because each missing pair is orthogonal
and each row of R sees only its matched pair. Also

    ∑ |vᵢ|² ≤ d − a − h/4,      ∑ |vᵢ′|² ≤ u − b − j/4.

For the first inequality the four projections onto R have disjoint
supports there, and Cauchy–Schwarz bounds the sum of squared norms
on P below by h/4. The other inequality is identical. Sum the Grams
of (vᵢ,−vᵢ′), subtract one quarter of the Gram of their sums, and
multiply by four. This gives a positive semidefinite matrix by
centering. Increasing its diagonals to the stated upper bounds gives T.

The [E-budget](06-near-rigidity.md) gives one more small block,

    K = (d,2c−d/3,4−u) ≥ 0.

In fact for E = Π_A+Π_B+Π_C − (3/2)(I+|ψ⟩⟨ψ|) with ψ unit in the
original inner product, |Efᵥ|² = tᵥ(1−tᵥ)/4. On summing over the missing
pairs,

    c − d/6 ≤ ∑ [f_{Dᵢ}, E f_{Uᵢ}]
             = c − ∑ t_{Dᵢ}t_{Uᵢ}/6
             ≤ √(d(4−u))/2.

The first inequality uses the cap and the last uses Cauchy–Schwarz.
To see that 2c−d/3 is nonnegative, the diagonals of M are at most
d−d²/9 and u−u²/9 by projection onto ψ. Both are at most 9/4, so
c ≥ d−9/4 ≥ 3/4. Since d ≤ 4, we get 2c−d/3 ≥ 1/6.

## 3. If at most six rows see both sides

Then r ≤ 6. Write H·G = tr(HG). All the matrices in the left column
below are positive definite. Take their inner products with the blocks
in the right column and sum.

    [[102,−122,−113],[−122,398,−100],[−113,−100,346]]   R₀
    (50,−122,302)                                         P₀
    (50,−113,268)                                         Q₀
    (302,−284,268)                                        M
    (32,−28,26)                                           T
    (22,−50,120)                                          K

Adding 52(6−r), the sum expands to

    0 ≤ 1242 − 1244d/3 ≤ −2,

a contradiction.

## 4. If at least seven rows see both sides

Both P and Q are nonempty. Indeed x belongs to P, and if Q were
empty, the four U-events would need twelve incidences with R, which
has at most nine rows. Thus one of P,Q has size one. Each Dᵢ has at
least three A-neighbours, as does each Uᵢ. If P is a singleton this
requires two rows in R per Dᵢ, and if Q is a singleton it requires
two per Uᵢ. Hence |R|=8, with exactly two rows per matching pair,
P={x} and Q={y}. In particular y sees every Uᵢ, and Π_P S_D = fₓ
since x sees no other C-events. This gives h=p and w=d−p.

For each row s of A put

    v_s = 2(Π_B+Π_C)f_s − f_s.

The B and C projections lie in mutually orthogonal neighbour spans.
Consequently |v_s|² = t_s, [v_s,ψ] = 3t_s, and for every neighbour
l of s we have [v_s,f_l] = [f_s,f_l]. For s in R witnessing pair i,
project v_s onto the three mutually orthogonal directions

    f_{Dᵢ},   f_{Uᵢ},   ψ−f_{Dᵢ}−f_{Uᵢ}.

Let L₁,L₂,L₃ be the sums over s in R of the respective squared projection
norms. By Bessel, r ≥ L₁+L₂+L₃. Summing the two-vector Gram matrices
of each direction and the corresponding projected vector gives

    F₁ = (2d,w,L₁) ≥ 0,     F₂ = (2u,z,L₂) ≥ 0,
    F₃ = (72−2d−2u,3r−w−z,L₃) ≥ 0.

Similarly, project v_y onto S_U and ψ−S_U. The squared projection
norms L₄,L₅ satisfy q ≥ L₄+L₅ and

    F₄ = (u,u−z,L₄) ≥ 0,      F₅ = (9−u,3q−u+z,L₅) ≥ 0.

Use these positive definite multipliers as in §3.

    [[72,−68,−115],[−68,846,−514],[−115,−514,694]]   R₀
    (190,−361,694)                                      Q₀
    (846,−766,694)                                      M
    (48,−126,340)                                       K
    (138,−318,734)                                      F₁
    (142,−322,734)                                      F₂
    (66,−220,734)                                       F₃
    (8,−66,556)                                         F₄
    (80,−210,556)                                       F₅

Adding 734(r−L₁−L₂−L₃) + 556(q−L₄−L₅), the sum expands to

    0 ≤ 2206 − 742d ≤ −20.

This excludes the final case. ∎

Both calculations use only integer matrices of orders two and three.
The leading principal minors of the two order-three multipliers are
(102,25712,37090) and (72,56288,814450), respectively.

Run [the optional checker](../search/six_four.py) with
`python -S search/six_four.py`. It verifies positive definiteness by
principal minors and checks each affine identity at zero and the
coordinate unit vectors.

## 5. The minimum-degree conclusion

**Theorem 3.93j (computer-assisted).** In every (10,10,10)
three-context GHZ realization, some event has **at most two
neighbours in one other context**. This holds over the reals
and the complex numbers in every dimension. More strongly, no
triangle-free tripartite supergraph of the support on the same
contexts can have all sixty side degrees at least three.

Suppose such a supergraph existed. Its maximum side degree is at
most six, since seven B-neighbours of an A-event would leave its
three or more C-neighbours identical B-neighbourhoods of size three,
contrary to Proposition 3.14. By
[Theorem 3.93f](25-projected-pairs.md#6-forcing-total-degree-ten)
an event has total degree ten. Its type up to order is (5,5) or
(6,4). The former contradicts
[Theorem 3.93h](29-five-neighbours.md) and the latter contradicts
Theorem 3.93i above. ∎

In particular one may take any maximal triangle-free extension.
If x in A has at most two B-neighbours there, then

    N_C(x) = C ∖ ⋃_{b in N_B(x)} N_C(b).

The inclusion from left to right is triangle freedom. The reverse
follows since a missing edge without a common neighbour could be
added. The event x can depend on the choice of extension.
