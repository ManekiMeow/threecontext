# A projection test for missing partners on one side

Use full context projections A,B,C. Put Ψ=ψψ†, S=2(A+B+C)−3I−3Ψ.
Denote unit rays by their event names with positive s_i=√p_i and
δ_i=1−9p_i. This note works in every dimension and all context sizes
over either field. All neighbourhood statements hold in triangle-free
extensions too.

## Any graph of missing transfers

**Theorem 3.48ar.** Choose any m events from A. Put Z_ij=⟨i,Bj⟩,
q_i=Z_ii and P=I−ss† where s is the column of state coefficients of
these events. Let K be **any** positive definite Hermitian correlation
matrix (K_ii=1). With ∘ denoting entrywise multiplication,

    K⁻¹ ∘ P + 4 K ∘ (Z−ss†) − 4 diag(q_i+p_i) ⪰ 0.                 (2a)

In particular suppose K_ij=0 on every distinct pair sharing a
B-neighbour. Then

    diag((K⁻¹)_ii / p_i) ⪰ K⁻¹ + 4K + 4I.                         (2b)

This last test only needs the probabilities and the graph of pairs
without a common B-neighbour. One can use any positive definite
correlation matrix supported on that graph and the diagonal.

*Proof.* Write W,U,V for matrices with columns

    W_i=Si,      U_i=(B−Ψ)i,      V_i=(2C−I)(i−s_i ψ)=W_i−2U_i.

Since 2C−I is a reflection, V†V=P. Also U†U=Z−ss† and
Re⟨V_i,U_i⟩=−q_i−p_i by triangle freedom, or by ‖W_i‖²=δ_i.
For arbitrary complex scalars r_i take R=diag(r_i). The squared
Frobenius norm

    ‖V R K^(−1/2) + 2 U R K^(1/2)‖²_F

is the quadratic form on r in (2a) with K replaced by its transpose.
Indeed the mixed trace is 4 Re tr(R† V† U R). The set of correlation
matrices is closed under transposition. When K has the indicated
support, K ∘ Z=diag(q_i). Congruence by diag(1/s_i) gives (2b). ∎

Another form retains all the q_i. For any real diagonal D the same
two matrices V,U give

    |∑ D_ii (q_i+p_i)| ≤ ‖(Z−ss†)^(1/2) D P^(1/2)‖₁,              (2c)

where the right side is the sum of singular values. Indeed the left
side is the absolute real trace of U D V†, and polar decomposition
preserves the nonzero singular values here. Taking all of A with
ten events and D=I recovers ∑(κ−1/2)²≤1/4 for the A,B pair.

In fact (2c) for **all** real D is equivalent to feasibility of the
following restricted completion problem. Given the two positive
semidefinite matrices Z−ss† and P, can they be the Grams of two
vector families U,V with Re⟨V_i,U_i⟩=−q_i−p_i? Their possible mixed
Grams are P^(1/2) T (Z−ss†)^(1/2) for arbitrary contractions T, by
Gram factorization in a space of unrestricted dimension. Conversely
one can realize T by the two isometries with block columns (I,0) and
(T,(I−T†T)^(1/2)). The possible real diagonals form a compact convex
set symmetric about zero. Its supporting value at D is the right
side of (2c) by trace norm duality. Separation proves the equivalence.
This test by itself does not recover the three projections.

## Consequences for one-sided missing neighbours

**Theorem 3.48as.** Two different events i,j of A with no common B-neighbour
satisfy

    p_i+p_j ≤ 27/125,      equivalently δ_i+δ_j ≥ 7/125.             (1)

Equality requires p_i=p_j=27/250 and |C|≥11. Thus in (10,10,10)
the events with p_i≥.108 in a given context pairwise share a neighbour
**on each side**. For unequal probabilities there is a stronger family
of inequalities. If i is rigid, then p_j≤8/81.

More generally if m events of A have pairwise disjoint B-neighbourhoods,
their total probability is at most the following value.

| m | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|
| Bound | 27/125 | 225/722 | 32/81 | 2375/5103 | 189/361 |
| Parameter t | 1/3 | 2/5 | 1/2 | 3/5 | 2/3 |

In particular a ten-event context has no six such events, even
without a size limit on either other context. Their total probability
would be at least 5/9 by the 1/9 cap on the four remaining events.

## Equal correlations and a two-event disk

To prove Theorem 3.48as, take m≥2 and 0<t<2. Put

    D=2+(m−2)t,    b=(m−1)t²,    H=t[3+2(m−2)t−b],
    X=t(11ᵀ−I),    K=I+X/2,

with 1 the all-ones vector. K is real positive definite and
(D I−X) K=(D−b/2)I. Multiplying (2a) by D−b/2 gives M⪰0, where

    M_ii = D δ_i + 4b p_i,
    M_ij = (t+H) Z_ij − H s_i s_j,   i≠j.                           (2)

The quadratic form on r equals

    ‖(W R+U R X) (D I−X)^(1/2)‖²_F.                               (3)

For two events this yields the disk inequality for all 0<t<2:

    |(4t−t³) Z_ij − (3t−t³) s_i s_j|
        ≤ 2√[(δ_i+2t²p_i)(δ_j+2t²p_j)].                            (4)

When Z_ij=0 and δ_i=0 divide by t and let t tend to zero to obtain
9p_j≤8δ_j, i.e. p_j≤8/81.

## Pairwise missing partners

With pairwise disjoint B-neighbourhoods all off-diagonal Z_ij vanish.
For H>0 the diagonal minus rank-one inequality in (2) reads

    H ∑_i p_i / [D δ_i + (4b+H)p_i] ≤ 1.                          (5)

For the displayed parameter choices 4b+H<9D, so the summand as a
function of p_i is strictly convex. Jensen gives

    ∑ p_i ≤ m D / [9D+(m−1)(H−4t²)].

This yields all five entries. Equality forces all probabilities
equal. Conditions (4),(5) retain the information about unequal
probabilities before Jensen. Condition (2) also applies when the
projections are nonorthogonal.

## Strictness in (1) when the third context has size ten

Suppose equality held. Then p_i=p_j=27/250 and M has kernel vector
(1,1) at t=1/3. Since D I−X>0, the vanishing norm in the proof gives

    S x = (ψ−B y)/3,        S y = (ψ−B x)/3,

where x=i/s_i and y=j/s_j. On a B-neighbour h of i the edge
formula gives ⟨h,x⟩−3s_h=s_h/3 since h⊥j. Thus
⟨h,x⟩=(10/3)s_h, so the B-neighbours of i have mass 3/10 and
‖Bx‖²=10/3. The same holds for j. Now

    2⟨x,Cy⟩−3 = ⟨x,Sy⟩ = (1−10/3)/3,

giving ⟨x,Cy⟩=10/9. Every common C-neighbour c has c⊥Bx,By by
triangle freedom, so ⟨c,x⟩=⟨c,y⟩=(10/3)s_c. Thus the mass of
common C-neighbours is 1/10.

If c in C sees i alone then c⊥Bx and c⊥y. Applying the formula
for Sy gives 2⟨c,By⟩−3s_c=s_c/3. Substituting into the edge
formula for Sx yields ⟨c,x⟩=(25/9)s_c. Since ⟨ψ,x⟩=1, the mass
of this private class is (1−1/3)9/25=6/25. The other private class
has the same mass, leaving 21/50 for neither. Under the 1/9 cap,
the four classes need at least 1+3+3+4=11 events. ∎

[Exact checker](../search/degree30/check_missing_projection.py) for the
scalar and matrix coefficients. With `--controls` it also tests (2a), (2b), (2), (4)
on H33 and its refinement, using all six context orderings.
