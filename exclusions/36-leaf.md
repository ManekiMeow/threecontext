# More restrictions on the neighbour of a leaf

**Proposition 3.116c (integer certificates).** In a (10,10,10)
realization, let x in C have just one neighbour b in B. Then

    2 ≤ |N_C(b)| ≤ 5,     2 ≤ |N_A(b)|,     |N_C(b)| + |N_A(b)| ≤ 8.

The statement holds in every dimension over ℝ or ℂ. It holds for
the actual support and also for **every triangle-free tripartite
supergraph in which x still has just one B-neighbour**.

## 1. Completing the other neighbourhood of x

A side degree of one is also one in the actual support, since each
event has positive probability and hence an actual neighbour on
each side. The two lower bounds follow from
[Propositions 3.116a and 3.116b](20-single-neighbour.md).
Every side degree is at most eight, including in the supergraph.
Indeed if an event saw nine or more vertices on one side,
triangle freedom and the total-degree bound of
[Theorem 3.19](04-support-structure.md) would force a unique
neighbour on its other side. That neighbour would also have a
unique neighbour on the first side, contrary to Proposition 3.116b.

If b sees six or more vertices in C, remove enough added edges
from b into C to leave exactly six. This is possible because
Proposition 3.116a bounds the **actual** reverse degree by six.
Put n = |N_C(b)|−1 and H = A ∖ N_A(b).
It suffices to address the following five cases.

* For n=1,2,3,4 suppose b has total degree at least nine,
  equivalently |H| ≤ n+2.
* For n=5 use only |H| ≤ 8, which follows from |N_A(b)| ≥ 2.

Add edges to make N_A(x)=H. This preserves triangle freedom since
the only B-neighbour of x is b. By
[Proposition 3.14](04-support-structure.md), all neighbourhoods
in either direction between a pair of contexts are distinct.
Indeed each length-three path there survives every addition.

Split C into groups 0,1,2 with respective sizes N₀,N₁,N₂.

    {x},    N_C(b) ∖ {x},    C ∖ N_C(b),      sizes 1, n, 9−n.

Every event in group 1 has all its A-neighbours in H. If n=1,
the sole such event has exactly two A-neighbours. It sees a
proper subset of H by distinctness, and at least two events by
[Proposition 3.83(d)](13-pair-reduction.md) since x is already a
leaf. This is the only extra condition in the case n=1.

## 2. Grouping by the middle event

Use the state-weighted vectors f with sum ψ in each context and

    [v,w] = 9 Re ⟨v,w⟩,     t_v = |f_v|² = 9p_v,     |ψ|²=9.

We have 3/44 ≤ t_v ≤ 1 by [Theorem 3.94a](19-small-probabilities.md)
and the probability cap. Also t_x ≤ 9/25 by Proposition 3.83(b).
Let X_i be the sum of f over group i, with mass |X_i|².

For Y=A,B, group each event z in Y by the three numbers d_i of its
neighbours in group i. In A, d₁>0 implies d₀=1. The triple (1,0,0)
is impossible there by Proposition 3.116b. In B, just b has d₀=1,
with triple (1,n,0). In all cases 1 ≤ ∑d_i ≤ 8.

Let P_z be projection onto the ray of z. For each triple sum the
following quantities over its events, taking real parts **after**
projection. The code names this table entry (Z,T,W,E,H), with
matrix H unrelated to the set in §1.

    Z = ∑_z 1,               H_ij = ∑_z [P_z X_i, P_z X_j],
    W_i = ∑_j H_ij,          T = ∑_i W_i = ∑_z t_z,
    E_i = ∑_z ∑_{v in group i} |P_z f_v|².

The matrix H is positive semidefinite. Since ∑ X_i=ψ, summing W_i
over triples gives |X_i|². Cauchy gives d_i E_i ≥ H_ii with
E_i=H_ii for d_i ≤ 1. Also ∑ E_i ≤ Z by orthogonality in C,
since each squared projection is t_v times a squared unit overlap.
The table imposes 3Z/44 ≤ T ≤ Z. The number |H| in §1 is the sum
of counts Z in A with d₀=1.

## 3. Grouping by two endpoints

Consider distinct events v,w of C in groups i,j. Group the ordered
pairs by i,j and two bits recording whether each of A,B contains a
common neighbour. For each profile sum the Gram matrix of ψ, f_v,
f_w and the following vectors on **each** side Y.

* For each endpoint take the sum of f on its private neighbours
  (neighbours of that endpoint alone), and the projection of its
  vector onto their span.
* For the common neighbours take their sum and the projections of
  both endpoints onto their span.

Empty cells are omitted when forced by the profile. For groups 0,1
the only common B-neighbour is b, all A-neighbours of the second
endpoint are common, and the first endpoint has no private B-neighbours.
Groups 0,2 share no B-neighbour. Two events in group 1 always share b.

Within a cell the inner product of a projection with the sum equals
its inner product with ψ. It is also the endpoint's inner product
with the sum. The two such inner products for one endpoint, on its
private and common cells on one side, add to its mass. Projection
idempotence fixes the inner products against the endpoints. Cells
in one context are mutually orthogonal. Across A and B the only
possible nonzero entries are between **opposite private** cells,
by triangle freedom. These entries are left free. When i=j, summing
over both orders makes the matrix invariant under exchange. The
checker uses the sums and differences of exchanged columns.

A common cell of size k has mass between k−1 and k by the cap
on it and its complement. Here k ≤ 7 by distinctness and the
degree bound eight. The mass of a neighbourhood is at most eight,
and the union has mass at most nine. Each pair has total mass at
least one, or at least 41/25 if neither endpoint is x (omit x and
seven other events). If both common cells are empty, include
9t_v+t_w ≤ 9 and its reverse by [Proposition 3.93(a)](13-pair-reduction.md).

To match the two groupings set δ=1 for i=j and zero otherwise.
For fixed i,j sum over all profiles. The number of pairs is
N_i(N_j−δ). The first endpoint's mass occurs N_j−δ times. The
following entries can be counted through the table of §2 on each
side, summing the right column over triples.

| Entry summed over pairs | Contribution per triple |
|---|---|
| Common size and mass | d_i(d_j−δ) times Z and T |
| Common projection inner product | H_ij − δ E_i |
| First endpoint against common sum | (d_j−δ) W_i |
| First endpoint's common projection energy | (d_j−δ) E_i |
| First endpoint's private projection energy | (N_j−d_j) E_i |
| First endpoint's private cell mass | (N_j−d_j)d_i T |

Indeed for a neighbour of v there are d_j−δ choices of a distinct
adjacent w and N_j−d_j choices of a nonadjacent w. Exchanging the
roles gives the second endpoint's entries.

## 4. Simultaneous sums

One more Gram matrix uses ψ, the X_i and, on each side Y, the vectors

    K_Yi = ∑_{z in Y} d_i(z) f_z,     L_Yi = Π_Y X_i.

These are sums over endpoints of their entire neighbourhood sums
and projections. Against X_j they give ∑ d_i W_j and ∑ H_ij,
respectively. On the same side, the K–K, K–L and L–L entries are
∑ d_i d_j T, ∑ d_i W_j and ∑ H_ij. Across sides they are precisely
the summed opposite-private entries of §3, since equal endpoints
and all cells sharing an endpoint contribute zero. Use ∑ X_i=ψ
and ∑_i L_Yi=ψ to impose the row sums and drop the final column
of each of these three families.

## 5. Integer verification

Run the [checker](../search/degree30/verify_leaf.py) from the
repository root with the [five certificates](../search/degree30/leaf.json.gz).

    python -S search/degree30/verify_leaf.py

The checker combines equations, nonnegative expressions and Gram
matrices with integer multipliers as in
[Theorem 3.93c](23-degree-moments.md). Every variable has absolute
value at most 900. Indeed a table variable sums at most ten terms
of magnitude at most nine. Each pair variable sums at most ninety
terms of magnitude at most nine, including the cell counts. The
last Gram matrix introduces no variables. Thus if the combined
expression has constant c and remaining coefficients a_i, then
0 ≤ c + 900∑|a_i|. Here are the exact upper bounds.

| n | Variables | PSD blocks | Upper bound |
|---|---:|---:|---:|
| 1 | 405 | 38 | −91067357494970353891 |
| 2 | 522 | 54 | −98771545185113530928 |
| 3 | 578 | 62 | −74945829639659416068 |
| 4 | 605 | 66 | −99682701005395148235 |
| 5 | 602 | 66 | −62764834237491085635 |

All five are strictly negative. ∎

Numerical discovery used the dual iterates from
`generate.solve` with zero objective, after
`generate_projections.select_equations`. Apply `generate.round_dual`
and insert zeros for the omitted equations. Solver status is not
used in the proof. Only the integer checks above certify exclusion.

## A leaf and three degree-two rows

**Corollary 3.116d (integer certificate).** In a (10,10,10)
realization, if a row in C has just one B-neighbour, at most
**two** C-rows can have exactly two B-neighbours. In particular
at least seven C-rows have at least three. This holds also in
triangle-free extensions of the support, with all degrees taken
in the extension.

Indeed suppose x has sole neighbour b and choose three
degree-two rows. Their three pairs of columns are disjoint from
each other and from b by the [forest theorem](37-forest.md).
Use the same argument as in §§2–5 above with the following
changes.

* Keep x in group 0, take the three selected rows as group 1 and
  all six other rows as group 2. Use no assumptions on the size of
  H or the total degree at b.
* In A keep all triples allowed by the general degree bounds
  except (1,0,0), still impossible by Proposition 3.116b. In B
  require d₀+d₁ ≤ 1 and exclude (1,0,0) by Proposition 3.116a.
  Exactly one column has d₀=1 and six have d₁=1.
* For pairs in groups (0,1) and (1,1) the common B-cell is empty.
  Otherwise leave both common-cell flags open. If x shares a
  B-neighbour with another row, the common B-cell has size one
  and x has no private B-neighbours. No other private cell is
  required to be empty.
* For every group-1 row the mass of its B-neighbourhood is between
  one and two. Its common B-cell with any other row has size at
  most two. The row mass is at most 14/15 by the sector bound
  M(9−M)/(9+3M) at neighbourhood mass M ≤ 2. Apply this bound
  both to the group total and within each pair profile.

With these changes the [same checker](../search/degree30/verify_leaf.py)
builds 690 variables and 76 positive semidefinite blocks.
The [sixth certificate](../search/degree30/leaf_three.json.gz) gives

    0 ≤ c + 900∑|a_i| = −98051774372933556749.

This proves the claim. ∎
