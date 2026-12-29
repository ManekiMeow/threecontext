# Coupling the two directions of one context

**Theorem 3.93an (integer certificates).** In every context of a
(10,10,10) realization **at least five events have three or more
neighbours on both sides**. This holds over ℝ or ℂ in all dimensions
and in triangle-free extensions.

In a context C containing a singleton the stronger bound seven
follows from [Theorem 3.93x](46-deficit.md). Otherwise each side
has at most three rows of degree two by
[Theorem 3.93aj](72-disjoint-four.md). Suppose six rows are low.
They must form disjoint triples X and Y, one of B-degree two,
the other of A-degree two. Write Z for the remaining four rows.
Each triple has one of the following patterns on its own side by
[Theorem 3.93u](43-degree-two-path.md).

    21     {1,2}, {2,3}, {4,5}
    111    {1,2}, {3,4}, {5,6}

The key additional constraint is to keep **the sum over Y** while
examining the three pairs of X, and conversely. This lets us equate
Gram entries for whole triples and charge the variance on the same
four remaining events in both descriptions.

## 1. One direction with two kinds of marks

First take X as the fixed triple. Use the
[two-path method](57-two-paths.md) with P projecting onto A and T
projecting across C,B. Use [u,v]=9 Re ⟨u,v⟩ and state-weighted f_i.
For a subset S of C let F_S be the sum of its f_i and P_S,T_S the
corresponding sums of projections. Take one marked row w among
the seven in Y∪Z. Set h=1 for Y and h=0 for Z. The local Gram
matrices G and the ray-projected matrices H are indexed by both h
and the mask M of contacts of w on the n named B-columns. As in
the two-path method, sum over marks after relabelling and divide
by seven.

Use the group Γ permuting equal components and independently
reversing components. Up to Γ the possible masks, encoded by bit
j−1 for column j, are as follows.

* For 21 use 0,1,2,5,8,9,10,13. No other row can contain a
  pair by [Theorem 3.93ac](55-path-exception.md) and
  [Theorem 3.93am](82-path-isolated.md).
* For 111 use 0,1,3,5,7,15,21,23,31,63. These encode all
  multisets of three contact counts from {0,1,2}.

In G include X,w and the n columns, with their projections, and
the sum z over unnamed B-neighbours of w. Use the same row
equations and inequalities as in the two-path method with three
fixed rows, seven choices of mark and 10−n unnamed columns.
In particular

    max(0,2−|M|) ≤ |z|² ≤ 10−n,

since w has at least three B-neighbours. Apply the variance
inequality to the six undisplayed rows and the 10−n unnamed
columns. When h=1 use t_w≤14/15 by the
[sector bound](35-three-hall.md), and for a=7,8,9 use

    d |Q f_w|² ≥ (a/5)t_w − (a/10)²

with (Q,d)=(P,2) and (T,7). Indeed d bounds the corresponding
number of neighbours by definition of Y and
[Theorem 3.116p](67-no-eight.md). Their f-sum has squared norm
at most d and inner product t_w with Q f_w. The right side
is a tangent to t_w².

## 2. Carrying the other triple through the average

Append F_Y,P_Y,T_Y to G. Use linearity and self-adjointness of
projections and [F_Y,f_w]=h t_w. In particular P_Y pairs with
f_i as with P_i, and T_Y pairs with f_i as with T_i for i in C.
On B-vectors u, [T_Y,u]=[F_Y,u]=[F_Y,Π_C u]. Use only the first
equality on z.

For S=Y,Z and also S equal to the group containing w with w removed,
use

    8[P_S,T_S] ≤ (|S|−1)|F_S|².

This follows from the usual variance inequality on
2P_i+2T_i−f_i. Here F_Z=ψ−F_X−F_Y and likewise for both
projections. Pair both expressions

    7 f_w + F_X − ψ,       7h f_w − F_Y

and their projections with the state, each of F_Y,P_Y,T_Y and
each orbit sum of the three vector types over X or the named
columns. The results sum to zero over the masks and h.
For each fixed pair of labels, meaning all labels except w,
its projections and z, we also have

    ∑_{M,h} (7h−3) ∑_{g in Γ} g G_{M,h} = 0

on that entry. Indeed, after summing over Γ the fixed entries
are independent of the relabelling for each mark, and three
of the seven marks have h=1.

Keep the projected tests in §§2–3 of the two-path method on
their original labels, using X as fixed rows. In particular the
three fixed ray projections are stored as averages over Γ. The
matrix K there uses all seven marks and those three projections.

## 3. Matching and verification

For the second system interchange X,Y and B,A, including the
roles of P,T. Equate the following quantities in the two systems
after this interchange, for each choice of vector types f,P,T.

* The sums of same-row inner products separately over X,Y,Z.
* Inner products of the sums on X with one another, those on Y
  with one another, and those on X with those on Y.

For example, the last cross term is obtained in the first
system by summing 7h times the inner product of the fixed
triple's sum with the chosen vector at w. Also the mass of
X∪Y is at least five, and the same variance inequality holds
on Z using F_Z=ψ−F_X−F_Y. When both patterns coincide we may
average the two feasible systems after swapping roles and keep
just one. This uses convexity and requires no graph symmetry.

The [integer data](../search/degree30/opposite_triples.json.gz)
give one contradiction for each unordered pair of patterns.
The [checker](../search/degree30/verify_opposite_triples.py)
clears all averages using 48, a multiple of both group orders.
A local variable has modulus at most nine times its (M,h)
frequency by Cauchy–Schwarz. Indeed each sum of orthogonal
events has squared norm at most nine. These frequencies sum
to one per system. Shared variables for the three ray projections
have modulus at most one. Charging the residuals with those
bounds gives three strictly negative upper bounds on nonnegative
combinations. ∎

    python -S search/degree30/verify_opposite_triples.py
    python search/degree30/audit_opposite_triples.py

The second command is an independent diagnostic of all linear
equalities using indefinite Hermitian examples.
