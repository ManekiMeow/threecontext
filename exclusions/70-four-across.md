# Eight rows all meet the same four columns

**Proposition 3.116r (integer certificates).** Under the hypotheses
of [Proposition 3.116o](66-leaf-path.md), suppose the second
row u has the remaining side degrees (3,5). Use the same groups

    R=N_B(u)∖{b},    L=N_A(u),    T=N_A(x)∖L,
    D=B∖({b}∪R),     P=A∖N_A(x),  V=C∖{x,u}.

Every row in V meets the four columns of R. The numbers k of
V-neighbours of individual columns satisfy

    2 ≤ k ≤ 4 on R and T,      3 ≤ k ≤ 4 on D,      k ≥ 2 on P.

In particular **every member of B other than b sees at least
three rows of C**. The two members of T have disjoint sets of
V-neighbours, each meeting at least two rows. These claims hold
over ℝ or ℂ in all dimensions.

## Proof

Use [Proposition 3.116g](52-leaf-four.md) with group sizes
1,4,5,3,2,5. All the hypotheses for its six-group tests hold,
as in [Proposition 3.116i](58-leaf-gap.md). No column in B
has just one C-neighbour. Indeed b has two, so this follows
from [Theorem 3.93w](45-leaf-edge.md) with B and C exchanged.
Thus the counts of R-columns with k=0 and D-columns with k=1
both vanish. Every T-column has k≥1 by
[Proposition 3.116b](20-single-neighbour.md).

The first integer certificate rules out any R- or T-column
with k=1. Use this conclusion in all subsequent tests. Four
more certificates rule out, respectively,

* a D-column with k=2,
* a P-column with k=1,
* a D-column with k≥5,
* an R- or T-column with k≥5.

For each test the sum of the indicated multiplicities in the
column tables must be at least one.

In the one-row table of Proposition 3.116g §5, suppose first
that the count of V-rows missing R is at least two. The sixth
certificate gives a contradiction. In the last case **exactly
seven** of the eight rows in V meet R. In the same table,
forget the mark on v by summing both cells of each group.
The vectors

    ψ, f_x, f_u,  Π_g W_i    (i fixed, as in §3 there)

are independent of v. Thus for every two such labels used,
eight times their inner product summed on the rows meeting R
equals seven times its sum on V. These are precisely the extra
equations of the last test. It gives a contradiction as well.

Every R-column meets T by maximality at its missing edge to x.
Thus any row in V meeting both members of T would have to miss
R. This proves the claimed disjointness. ∎

Run the [checker](../search/degree30/verify_leaf_four_rows.py)
with [these data](../search/degree30/leaf_four_rows.json.gz).

    python -S search/degree30/verify_leaf_four_rows.py

The upper bound c₀+450∑|e_i| from Proposition 3.116g is negative
in each test. Numerical discovery used Clarabel and the factor
refinement of Proposition 3.116i. Verification uses integer
arithmetic only.
