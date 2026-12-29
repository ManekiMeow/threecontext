# The second row at h=5 must have side degrees three and four

**Proposition 3.116s (integer certificates).** Choose any maximal
triangle-free tripartite extension of a (10,10,10) support.
If x in C sees just b in B and exactly five members of A,
and b sees precisely x,u in C, then u sees **three members
of A and four members of B**. This holds in every dimension
over ℝ or ℂ.

## Covering V by three columns

By [Proposition 3.116o](66-leaf-path.md) it suffices to
exclude the side degrees (3,5) at u. Use the notation of
[Proposition 3.116r](70-four-across.md),

    L=N_A(u),     T=N_A(x)∖L,       P=A∖N_A(x),
    R=N_B(u)∖{b}, D=B∖({b}∪R),     V=C∖{x,u}.

Write ℓ for the number of rows in V meeting L and k_y for
the number of V-neighbours of y in L. Then

    ℓ ≤ ∑_{y∈L} k_y.

No row of V sees all three members of L by the incomparability
of its A-neighbourhood with that of u, as in
[Proposition 3.116j](60-leaf-low.md). Every D-column meets L,
since otherwise its edge to u could be added. If ℓ≥6 no
D-column sees all three members of L either. Indeed such a
column could see at most 8−ℓ≤2 rows of V, but it must see at
least three by Proposition 3.116r.

The certificates rule out the following conditions.

| Tests | ℓ | Further condition |
|---|---:|---|
| 4 | ≤4 | None |
| 5,6 | 5,6 respectively | None |
| 74,84 | 7,8 respectively | Some k_y≥4 |
| 73,83 | 7,8 respectively | At least two k_y≥3 |
| 72 | 7 | All k_y≤4 and at most one k_y≥3 |

For ℓ=7 or 8, the two middle degree tests imply
∑ k_y≤3+2+2=7. This excludes ℓ=8, and test 72 excludes the
remaining case ℓ=7.

## Matching Gram tables

Use the [six-group construction](52-leaf-four.md) with sizes
1,4,5,3,2,5. Impose the column bounds of Proposition 3.116r,
omitting the D upper bound for test 4. Set all sums over
V-rows missing R to zero. Test 4 only adds the upper bound
on ℓ. For all other tests match the fixed-label Gram on the ℓ
rows meeting L by the same method as for R in Proposition 3.116r.

Also use the [local construction](60-leaf-low.md) with x,u,b
and all of L as fixed labels 0 through 5. The complete lists
are x into B, u into A and b into C. Omit the side-degree-two
bound on u. The possible contact patterns for a single
additional event are

* in A, {x} or {b},
* in B, {u} or a nonempty subset of L,
* in C, any proper subset of L.

Fix the multiplicities of {x}, {u}, ∅ as 2, 4, 8−ℓ respectively
on all fixed-label products. If ℓ≥6 set the fixed-label
products for the pattern L in B to zero as well. Each member
of L has k_y≤5 and at most seven neighbours outside the fixed
list, by [Theorem 3.116p](67-no-eight.md) and
[Theorem 3.93m](34-strict-total.md). Average over all
permutations of L without assuming any symmetry of the
graph or vectors.

Identify the masses of D,R,T,P between the two constructions.
For v in V group by whether it meets L. In each class equate
the count, total number of contacts into L, and summed Gram
entries of the following vectors.

* Use ψ, f_x, f_u, f_v, f_b, P_b f_x, P_b f_u.
* Use Π_A f_u, Π_B f_u, Π_A f_x, Π_A f_b, Π_A f_v, Π_B f_v.
* Split L according to contact with v. For each of the two
  cells take the projections of ψ, f_x, f_u onto it. Also
  take the projection of f_v on the cell meeting v.

Each equality follows before summation by decomposing the
same vector into the corresponding event projections, as in
[Proposition 3.116o](66-leaf-path.md). The degree tests use
the multiplicities in the L-column table.

## Verification

Run the [checker](../search/degree30/verify_leaf_triad.py)
with [these data](../search/degree30/leaf_triad.json.gz).

    python -S search/degree30/verify_leaf_triad.py

The bound 450 on variable moduli from Proposition 3.116o
covers both constructions. In each test the exact integer
sum of Gram squares, nonnegative multiples of inequalities
and unrestricted multiples of equalities gives a constant
plus 450 times the sum of absolute nonconstant coefficients
strictly below zero. ∎
