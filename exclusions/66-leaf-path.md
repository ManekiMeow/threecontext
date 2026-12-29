# The other neighbour when a singleton sees exactly five opposite events

**Proposition 3.116o (integer certificates).** Choose any maximal
triangle-free tripartite extension of a (10,10,10) support.
Let x in C see just b in B and exactly five members of A,
and let b see precisely x,u in C. Then the side degrees of u
towards A and B respectively are

    (3,4) or (3,5).

This holds in every dimension over ℝ or ℂ.

## Three small graphs

By [Propositions 3.116i](58-leaf-gap.md) and
[3.116j](60-leaf-low.md), u has three neighbours in A
and three to five in B. Suppose it has three in B. Use
[the earlier notation](52-leaf-four.md). Then

    L=N_A(u) ⊂ N_A(x),    T=N_A(x)∖L,    R=N_B(u)∖{b},
    P=N_A(b)=A∖N_A(x),    D=B∖({b}∪R),   V=C∖{x,u}.

Both T and R have size two. Every member of R sees T by
maximality at the missing edge to x. It cannot see L since
it sees u. Likewise each member of T sees R by maximality
at its missing edge to u. It cannot see b since it sees x.
Thus up to relabelling T and R there are three possibilities
for the graph between them.

| Graph | Edges from T={3,4} to R={5,6} |
|---|---|
| Matching | 35,46 |
| Path | 35,36,46 |
| Complete | 35,36,45,46 |

## Seven fixed events

Use the [local Gram construction](60-leaf-low.md) with
x,u,b,T,R as the fixed events 0 through 6. The complete lists
are now x into B, u into B and b into C. For a single additional
event w the contact patterns with the seven fixed events are

* in C, any independent subset of T∪R,
* in B, any subset of T,
* in A, either {x,u} or {b} together with any subset of R.

Indeed the two alternatives in A correspond to L and P. The
first pattern has multiplicity three, so the summed table on
the fixed labels there equals three times the original Gram.
Use exactly the mass bounds of the local construction with
the following changes. Omit the side-degree-two bound on u.
For every event i in B∖{b} use t_i≥292/1000, since t_b≤708/1000
and every other event has mass at most one.

Each member of R sees V, since otherwise it would be a
singleton in B towards C while b has degree two, contrary
to [Theorem 3.93w](45-leaf-edge.md). Each member of T sees V by
[Proposition 3.116b](20-single-neighbour.md), since a singleton
there would point to x. Each missing edge between T,R has
a witness in V by maximality. For each member of T∪R impose
also the total degree upper bound nine from
[Theorem 3.93m](34-strict-total.md). These are linear bounds
on multiplicities. Average over the permutations of T and R
preserving the chosen edge set, without assuming any symmetry
of the extension or the vectors.

The complete case already gives a contradiction.

## Matching the two Gram constructions

For the other two cases also use the entire
[six-group construction](52-leaf-four.md) of Proposition 3.116g
with sizes 1,2,7,3,2,5 for b,R,D,L,T,P. Match the masses
of D,L,P to the sums in the local construction.

In the one-event tables for v in V group by two bits recording
whether v sees R and T. This requires forgetting the L bit in
the six-group construction. For each bit pair equate counts,
incidences with R and T separately, and the Gram sums on all
of the following vectors.

* Use ψ, f_x, f_u, f_v, f_b, P_b f_x, P_b f_u.
* Use Π_A f_u, Π_A f_x, Π_A f_b, Π_A f_v, Π_B f_v. In the
  six-group construction these are sums of the relevant cell
  projections.
* Split each of R,T according to contact with v. For each cell
  take the projections of ψ and f_v, and also of f_u in R
  or f_x in T. A projection of f_v onto a cell it misses
  is zero.

All these identifications are pointwise before summation. The
six-group quantities are invariant under the permutations used
in the local construction.

## Integer verification

Run the [checker](../search/degree30/verify_leaf_path.py) with
[these data](../search/degree30/leaf_path.json.gz).

    python -S search/degree30/verify_leaf_path.py

The checker evaluates integer combinations of
equalities, inequalities and Gram squares, with nonnegative
weights on the last two. The variable bound
450 from Proposition 3.116g covers both constructions and
their averages. The resulting constant plus 450 times the sum
of absolute nonconstant coefficients is strictly negative in
each case. ∎

Numerical discovery used Clarabel and the factor refinement
described in Proposition 3.116i. The verification is independent
of both.
