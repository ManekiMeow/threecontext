# Stronger triple expansion in the presence of a leaf

**Theorem 3.93q (integer certificates).** In a positive ten-event
context C suppose a row d₁ sees just one event of B. Then **every
three rows containing d₁ see at least five B-events**. The other
two contexts can be of arbitrary size. This holds over ℝ or ℂ in
every dimension.

In a (10,10,10) realization, if x in A sees six events of B and
three events of C, every one of those C-events has at least two
actual B-neighbours. Indeed all their neighbours in B are confined
to the four B-events missed by x. Here the neighbourhoods of x may
be taken in any triangle-free extension.

## Reduction to three shapes

Use the actual support. Suppose d₁,d₂,d₃ see at most four columns,
labelled 1,2,3,4, with d₁ seeing only 1. By
[two-row expansion](33-two-hall.md), each of d₂,d₃ sees at least
two of 2,3,4. Their B-neighbourhoods are incomparable by
[Proposition 3.92(d,e)](13-pair-reduction.md), since d₁ is a leaf.
They cannot both have degree two, since this would give two
intersecting edges disjoint from a singleton, excluded by the L2
certificate in [the forest proof](37-forest.md). This uses only
that C has size ten. Thus the possibilities up to relabelling are

    {1}, {1,2,3}, {1,2,4}
    {1}, {1,2,3}, {2,3,4}
    {1}, {2,3},   {1,2,4}.

## The fourth row

The first two shapes are excluded directly. In the last shape any
fourth row seeing column 2 must miss 3 by incomparability with d₂,
and cannot see both 1 and 4 by incomparability with d₃. Its contacts
among the four columns are therefore {2}, {1,2} or {2,4}. In each
case a fourth-row certificate gives a contradiction. Consequently
column 2 sees only d₂,d₃. A final certificate using this additional
column equation rules out the last shape.

For each certificate take the Gram matrix G and the expression D≤0
of [the forest proof, §1](37-forest.md#1-the-certificate-for-a-set-of-rows),
on the listed m rows and four columns. The three original row-sum
equations hold throughout. The fourth row need not be confined to
the four columns. There is **no** row-sum equation for it. If two
listed rows have disjoint contacts on the four columns their
B-projections are orthogonal, since at least one of the two is
confined there. In the last test use also

    t₂ − [f₂,f_{d₂}] − [f₂,f_{d₃}] = 0

where 2 denotes the column. Encode a row by the sum of 2^(j−1)
over the columns j it sees among the four.

| Row codes | Column equation | Order | Scale |
|---|---|---|---|
| 1,7,11 | no | 22 | 128 |
| 1,7,14 | no | 22 | 64 |
| 1,6,11,2 | no | 25 | 512 |
| 1,6,11,3 | no | 25 | 64 |
| 1,6,11,10 | no | 25 | 64 |
| 1,6,11 | yes | 22 | 64 |

In each case the [integer data](../search/degree30/leaf_triples.json)
give a positive definite matrix M with tr(MG) equal to the scale
times D modulo the indicated equations. Since |ψ|²=9, this makes
D strictly positive, a contradiction. ∎

Run the [checker](../search/degree30/verify_leaf_triples.py)
from the repository root.

    python -S search/degree30/verify_leaf_triples.py
