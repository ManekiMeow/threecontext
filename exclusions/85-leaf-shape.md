# The two possible graphs between T and R

**Proposition 3.116aa (integer certificates).** In the setting of
[Proposition 3.116z](84-leaf-cover.md), the two members of T see
subsets of R of sizes either **one and two, disjoint**, or **two
and two, overlapping in one member**. Furthermore **each member of R
sees exactly three or four members of C**. Thus, writing p for the
number of V-rows meeting R and k_z=|N_V(z)| for z in R,

    6 ≤ p ≤ ∑_{z∈R} k_z ≤ 9,     2 ≤ k_z ≤ 3.

For p=8 this allows only one excess incidence. Either every row
meets R exactly once and the sorted k-list is 233, or exactly
one row sees two members of R and all other rows see one,
with k-list 333. These conclusions hold over ℝ or ℂ in all
dimensions.

## Four possibilities before the tests

Use T={3,4}, R={5,6,7}. Each member of T meets R, and the two
neighbourhoods cover R, as in [Proposition 3.116o](66-leaf-path.md).
By Proposition 3.116z, at most one member of T meets all of R.
The possible incidence graphs up to relabelling are therefore

| Code | R-neighbours of 3 | R-neighbours of 4 |
|---|---|---|
| 31 | 567 | 7 |
| 32 | 567 | 67 |
| 21 | 56 | 7 |
| 22 | 57 | 67 |

For 31 or 32, p=6 and k_3=2 by Proposition 3.116z. Every
V-row missing R sees 3, since 3 must see at least two rows
and these are the only two it can see. Each z in R has k_z=2
or 3. Exclude 31 directly and 32 by distinguishing the two
possible values of k_5.

For 21 or 22 it remains to exclude k_z=4, which would force
p=8 by Proposition 3.116z. In either graph the swap of
5 and 6 preserves the graph after a possible swap of 3 and
4, so it suffices to test z=7 and z=5 in each graph.

## Seven integer tests

Use just the local Gram construction from
[Proposition 3.116o](66-leaf-path.md) with eight fixed events
x,u,b,T,R labelled 0 through 7. As there, a further B-event
sees any subset of T on this list. A further A-event has
pattern {x,u} or {b} together with any subset of R. A further
C-event sees an independent subset of T∪R subject to the
above restriction on the rows missing R. Use the same
multiplicity of three on {x,u} and the same degree bounds,
with the strengthened lower bound of two V-neighbours on
each member of T∪R. Each missing edge between T and R has
a witness in V by maximality. Also use k_z≤3 on R for 31
and 32 and k_z≤4 otherwise.

On all products of fixed labels impose the multiplicities
p for V-rows meeting R and k_z for V-rows seeing a distinguished
z when specified. Average over relabellings preserving T, R,
the incidence graph and the distinguished vertex.

Use one additional family of zero entries. If a and j are
distinct adjacent named events and Y is a third context,
the projection of f_j onto Y is orthogonal to the ray a by
triangle freedom. Hence [P_a f_i, Π_Y f_j]=0 for every i,
also if the projection onto Y is restricted to a single
event. This remains true for any distinct target contexts
in the checker, since the nonzero projections considered
are onto contexts other than the source context.

Run the [checker](../search/degree30/verify_leaf_shape.py)
with [these data](../search/degree30/leaf_shape.json.gz).

    python -S search/degree30/verify_leaf_shape.py

The bound 81 on the local variables from
[Proposition 3.116j](60-leaf-low.md) applies unchanged.
All seven integer bounds c₀+81∑|e_i| are strictly negative. ∎
