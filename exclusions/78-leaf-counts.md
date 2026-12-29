# The three common neighbours of a singleton and its second row

**Proposition 3.116v (integer certificates).** Choose any maximal
triangle-free tripartite extension of a (10,10,10) support.
Let x in C see just b in B and let b see precisely x,u in C.
If u has three A-neighbours, then **each of these three sees
between three and six members of C**. The result holds over
ℝ or ℂ in all dimensions.

Write L=N_A(u) and V=C∖{x,u}. Since N_A(b)=A∖N_A(x) by
maximality, L is contained in N_A(x). Distinguish y in L.
Then k=|N_V(y)|≤5 by [Theorem 3.116p](67-no-eight.md).
We exclude k=0 and k=5.

Use just the six fixed events and the local Gram construction
of [Proposition 3.116s](73-leaf-triad.md), before any
multiplicity restrictions. The possible contact patterns in
that proof use only the hypotheses here. In particular every
further B-event missing u has a neighbour in L and every
further C-event misses a member of L. Allow the full pattern
L in B. Omit the degree restrictions on y and average only
over the swap of the other two members of L. Use label 3 for
y. In the summed tables for further C-events, sum the
fixed-label entries over patterns containing 3. Each such sum
equals k times the corresponding original Gram entry.

Run the [checker](../search/degree30/verify_leaf_counts.py) with
[these data](../search/degree30/leaf_counts.json.gz).

    python -S search/degree30/verify_leaf_counts.py

The bound 81 on the local variables from
[Proposition 3.116j](60-leaf-low.md) still applies. In each
case the integer upper bound c₀+81∑|e_i| for a nonnegative
combination of Gram squares and inequalities plus a linear
combination of equalities is strictly negative. ∎
