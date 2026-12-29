# The two triples cover at least five and six rows

**Proposition 3.116z (integer certificates).** Choose any maximal
triangle-free tripartite extension of a (10,10,10) support.
Let x in C see just b in B and exactly five members of A,
and let b see precisely x,u in C. By
[Proposition 3.116s](73-leaf-triad.md), the sets

    L=N_A(u),       R=N_B(u)∖{b}

are both triples. As before put T=N_A(x)∖L, P=N_A(b),
D=B∖({b}∪R), V=C∖{x,u}, and k_y=|N_V(y)|. Then

* at least five rows of V meet L and at least six meet R,
* k_y≥2 for y in T,R,P, and
* k_y≤4 for y in R, with k_y=4 possible only if every row
  of V meets R.

In particular every column in A or B has at least two
C-neighbours. Every column touching x or u except b has at
least three. These conclusions hold over ℝ or ℂ in all
dimensions.

## Counting the rows meeting L

Use [Proposition 3.116g](52-leaf-four.md) with group sizes
1,3,6,3,2,5 and the following bounds on k.

| Group | R | D | L | T | P |
|---|---:|---:|---:|---:|---:|
| Range | 1–6 | 2–7 | 1–4 | 1–6 | 1–7 |

Use [Proposition 3.116v](78-leaf-counts.md) on L, the universal
[side cap seven](67-no-eight.md) for the other upper bounds,
and positivity on P. The lower bounds on R,D,T follow as in
[Proposition 3.116r](70-four-across.md).

Write ℓ and p for the numbers of rows meeting L and R
respectively among V. Also use the six fixed labels x,u,b,L
from [Proposition 3.116s](73-leaf-triad.md). Impose the same
matching of Gram entries with the six-group model. Here R
has size three, ℓ is left free and D-columns may meet all of
L. Impose 1≤k_y≤4 and total degree at most nine on y in L,
using the pattern multiplicities. The first two certificates
exclude, separately, any P-column with k_y=1 and ℓ≤4.
Given these conclusions the next two exclude a T-column with
k_y=1 and an R-column with k_y=1, respectively.

## Counting the rows meeting R

Retain the six-group tables and these four new bounds, now
matching a local Gram construction fixing x,u,b,R. Its
complete lists are x and u into B and b into C. Patterns for
an additional event are

* in C, any subset of R,
* in B, the empty set,
* in A, either {x,u} for L, {x} plus any nonempty subset of
  R for T, or {b} plus any subset of R for P.

Indeed every T-column meets R by maximality at its missing
edge to u. Fix the multiplicities of L,T,P on all the
fixed-label products. Every R-column meets T by maximality
at its missing edge to x and has at most eight neighbours
outside the fixed list by [Theorem 3.93m](34-strict-total.md).
Average over permutations of R.

Match masses of D,L,T,P. For each of the two classes of v
in V distinguished by contact with R, match the count,
total incidences with R, and all the common Gram entries of
Proposition 3.116s with the split on L replaced by a split
on R. This means using projections of ψ and f_u onto both
R-cells and of f_v onto the one meeting v. All other
vectors in that list are unchanged. The fifth certificate
excludes p≤5.

For the last four certificates use only this local construction.
Distinguish a member z of R and average over the swap of the
other two. Apply the bounds p≥6 and k_y≥2 for each y in R,
along with its degree and contact bounds just given. For every
prescribed value of k_z or p, fix the sums of fixed-label
products over the corresponding patterns in C. The first
two tests exclude k_z=5,6. The last two exclude k_z=4 with
p=6,7 respectively.

## Incidences between T and R

If one member of T meets all of R, its at least two
V-neighbours must miss R. Thus p=6 and its V-neighbourhood
consists exactly of these two rows. Both members of T
cannot meet all of R, since they would have identical
C-neighbourhoods by the preceding argument, contrary to
[Proposition 3.14](04-support-structure.md).

Consequently for p≥7 there are only two possibilities up to
relabelling. The two members of T see subsets of R of
sizes 1,2 with no overlap, or sizes 2,2 with overlap one.
Indeed both subsets are nonempty and their union is R.

## Integer verification

Run the [checker](../search/degree30/verify_leaf_cover.py)
with [these data](../search/degree30/leaf_cover.json.gz).

    python -S search/degree30/verify_leaf_cover.py

In each test the exact integer combination of Gram squares,
nonnegative multiples of inequalities and unrestricted
multiples of equalities gives c₀+450∑|e_i|<0, using the
variable bound of Proposition 3.116s. ∎
