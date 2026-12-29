# Expansion of the neighbourhood of one event

**Theorem 3.48an.** In any positive realization with two ten-event contexts A,B and arbitrary
third context C, let x in A have d neighbours in B. Call an event
other than x in A a B-partner if it shares a B-neighbour with x.
Write k₀ for the number of these partners and M_B, M_C for the total
probabilities of non-neighbours of x in B and C respectively. Use any
triangle-free extension, over ℝ or ℂ in any dimension.

* If 4≤d≤7 then k₀≥d+1. In other words, the d neighbours of x
  together see **at least d+2** events back in A, including x.
  This strengthens [strict Hall expansion](32-middle-hall.md)
  for these particular sets of rows.
* At the following smaller values the indicated inequalities are
  necessary.

        d    upper bound on k₀       conclusion
        2             4              M_B > 8.15 p_x
        3             3              M_B > 7.30 p_x
        3             4              M_B > 6.55 p_x
        4             5              M_B > 5.70 p_x  and  M_C > 6 p_x

Consequently a global probability maximum in (10,10,10) has at
least four partners on a degree-three side and at least five on a
degree-four side. If both degrees are four, there are at least
**six partners on each side**, so at least **three distinct events**
share neighbours with x on both sides. Indeed the only degrees are
three and four by [Corollary 3.48aa](117-center.md) and each
non-neighbour has probability at most p_x.

## Ten or eleven vectors

Use weighted vectors f_i=√p_i g_i with state-positive phases. Let X=f_x
and let Y be the sum over its neighbours in B. Assuming k₀≤k, choose
exactly k other events in A containing all B-partners and write U
for their sum, R=ψ−X−U. Write A,B,C for the full context projections.
Use the real Gram matrix G of

    ψ, X, U, BX, CX, BU, CU, Y, AY, CY.

In the last test for M_C also include L, the sum of C-neighbours.
These are the identities used.

* A displayed projection minus its source is orthogonal to all
  displayed vectors in the target span, including ψ.
* For W=X,U,Y (also L when present), W is orthogonal to ψ−W.
  We have X ⟂ U. Also Y,BX are orthogonal to CX by triangle freedom
  and to R by the choice of U. The vectors X,BX are orthogonal to
  ψ−Y by support and the state expansion.
* When present, L is orthogonal to Y,BX by triangle freedom.
  The vectors X,CX are orthogonal to ψ−L.

For a sum W of m events from one context put V(W)=2(P+Q)W−W,
using the projections onto the other two. Each individual event
vector f satisfies ‖V(f)‖²=‖f‖² by triangle freedom. Hence
‖V(W)‖²≤m‖W‖² by Cauchy. Use this on

    (W,m) = (U,k), (R,9−k), (Y,d), (ψ−Y,10−d).

For each of (d,k)=(4,4),(5,5),(6,6),(7,7), the
[integer coefficients](../search/degree30/side_partners.json) give
a positive definite matrix H such that tr(HG) equals a nonnegative
linear combination of these four nonpositive differences, modulo the
listed identities. In the five further tests add one more difference

    100 ‖ψ−Y‖² − r ‖X‖²     or     100 ‖ψ−L‖² − s ‖X‖²,

where r or s is the claimed factor times 100. If the bound fails the
same contradiction follows, since G is positive semidefinite and
nonzero. The [checker](../search/degree30/check_side_partners.py)
builds twice each quadratic form by polarization and checks all
leading minors using integer arithmetic. ∎

    python -S search/degree30/check_side_partners.py

## A maximum-probability event must share neighbours on both sides

**Theorem 3.48ao.** In any positive (10,10,10) realization let x in A attain
the largest probability among all thirty events. Some **single** other
event of A shares a B-neighbour with x **and** a C-neighbour with x.
This holds over ℝ or ℂ in every dimension and in any triangle-free
extension. In particular x lies on a four-cycle visiting all three
contexts.

Call the other events of A sharing a B-neighbour with x its B-partners.
Define C-partners analogously. Here is a local form of the claim,
with no low-degree or symmetry assumption.

* If the two lists are disjoint, a list of length at most three requires
  non-neighbour mass greater than 7p_x on its side. A list of length at
  most four requires non-neighbour mass greater than 6p_x.
* If A has ten events and x has exactly three B-neighbours and exactly
  four B-partners, disjoint lists require non-neighbour mass **greater
  than 7p_x in B**.

These local statements have no size restriction on B or C, and the
first has none on A either. Non-neighbour mass in B means the sum of
probabilities in B outside the neighbourhood of x.

To see the consequence for a maximum, [Corollary 3.48aa](117-center.md)
gives degrees three or four on both sides. If the partner lists were
disjoint, one would have length at most four, say the B-list. The
first statement would force degree three and exactly four partners,
because at degree d the non-neighbour mass is at most (10−d)p_x.
The second then gives a contradiction. This also applies to every x
having degrees at least three on both sides for which the **average**
non-neighbour probability on each side is at most p_x.

### 1. A seven-vector inequality

Write f_i=√p_i g_i with state-positive phases, so that each context sums
to ψ. Write X=f_x. Let Y,Z be the sums over the B,C neighbours of x and
S the sum over its B-partners. Take

    U=Π_B S,       L=(2Π_C−I)S,       s=‖S‖².

By triangle freedom, V_i=(2Π_B+2Π_C−I)f_i has squared norm p_i for each
i in A. Indeed Π_B f_i and Π_C f_i are orthogonal. Cauchy over a list
of at most k B-partners gives

    ‖2U+L‖² ≤ k s.                                                       (1)

Here are all the identities needed. Use real parts of inner products
throughout.

* For W=X,S,Y,Z we have ⟨W,ψ−W⟩=0. Also ⟨X,Y−X⟩=⟨X,Z−X⟩=0
  by the state sums, and ⟨X,S⟩=⟨Y,Z⟩=0.
* By definition ψ−X−S is orthogonal to Y. Disjoint partner lists mean
  S is orthogonal to every C-neighbour of x. Thus S ⟂ Z and
  L ⟂ X,Z since Π_C X is supported there.
* U−S is orthogonal to ψ,Y,U. Finally ⟨L,ψ⟩=‖L‖²=s by reflection.

For the real Gram matrix G in the order X,ψ,S,Y,Z,U,L the
[checker](../search/degree30/check_max_cross.py) gives a positive
definite integer matrix M of order seven and positive integers m,h
for each row of this table.

    k     1   2   3   4   5
    ρ    13   9   7   6   5

Direct expansion using only these identities gives

    0 < tr(MG) = m (1−‖Y‖²−ρ p_x) + h (‖2U+L‖²−k s).

Thus (1) gives non-neighbour mass greater than ρ p_x.

### 2. Three neighbours and four partners

Suppose now that A has ten events. Denote the three neighbours in B
by their weighted vectors y₁,y₂,y₃ and the four partners by u₁,…,u₄.
Thus Y=∑y_j, S=∑u_i. Put

    R=ψ−X−S,        V_R=(2Π_B+2Π_C−I)R.

There are exactly five remaining A-events. Cauchy gives
‖V_R‖²≤5‖R‖² as in (1). Suppose also that ‖ψ−Y‖²≤7‖X‖².

Each u_i sees a nonempty subset of the three y_j. The following
five possibilities suffice, up to permuting the two lists. A string
specifies the exact set of neighbours among the three. A star leaves
all contacts unrestricted.

    1    1    *    *
    123  *    *    *
    12   12   *    *
    12   23   *    *
    12   1    2    3

Indeed, in the absence of the first two patterns all singleton lists
are distinct and every list has length one or two. There must then be
a double. Two doubles are equal or distinct, giving the middle two
cases, while a unique double gives the last.

Take the real Gram matrix G of these 25 vectors, writing A,B,C for
the corresponding projections in the list and below.

    X, ψ, BX, CX,   (u_i), (Bu_i), (Cu_i),   (y_j), (Ay_j), (Cy_j).

Use the following identities.

* Each displayed projection minus its source is orthogonal to all
  displayed vectors known to belong to its target context span,
  including ψ.
* The given weighted events are orthogonal within each context and
  have state inner product equal to their squared norm. Also R is
  orthogonal to the y_j and to BX, and ψ−Y is orthogonal to X,BX.
* Every u_i and y_j is orthogonal to CX by disjointness and triangle
  freedom respectively. Each displayed event has mutually orthogonal
  projections on its other two contexts.
* For every specified contact ij, Cu_i ⟂ Cy_j by triangle freedom.
  For every specified absence u_i ⟂ y_j.

For each pattern the [integer data](../search/degree30/max_partner.json)
supply coefficients for a positive definite matrix M with

    tr(MG) = m (‖ψ−Y‖²−7‖X‖²) + h (‖V_R‖²−5‖R‖²),     m,h ≥ 0,

modulo exactly these identities. The right side is nonpositive but G
is positive semidefinite and nonzero. This proves the second statement. ∎

Both checkers use integer arithmetic. They construct the matrices by
polarizing the displayed forms with the supplied multipliers and check
all leading principal minors by fraction-free elimination.

    python -S search/degree30/check_max_cross.py
    python -S search/degree30/check_max_partner.py
