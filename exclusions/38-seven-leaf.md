# Eight almost rigid rows and a (7,2) event

**Theorem 3.93p (integer certificates).** Suppose x in A sees
seven B-events and two C-events in a (10,10,10) GHZ realization.
Each of those two C-events has at least **two actual B-neighbours**.
Their B-neighbourhoods are therefore, up to relabelling,

    {1,2}, {1,3}     or     {1,2}, {1,2,3}.

The conclusion holds also when the neighbourhoods of x are taken
in any triangle-free extension. No minimum degree on the other
vertices is assumed. The proof works in all dimensions over ℝ or ℂ.

## 1. A test for any eight rows missing a common column

As in [the middle Hall argument](32-middle-hall.md), write
[v,w]=9 Re ⟨v,w⟩, |v|²=[v,v], and f_i for the state-weighted
vectors, with [ψ,f_i]=|f_i|²=t_i≤1 and sum ψ in each context.
For i in C set

    V_i = 2(Π_A+Π_B)f_i − f_i.

Triangle freedom gives |V_i|²=t_i. Use the same definition at
other vertices with the two opposite contexts. For any set S of
rows from a single context, put

    Δ(S)=|S| ∑_{i in S} t_i − |∑_{i in S} V_i|² ≥ 0,

where |S| in front of the sum is the cardinality. This follows by
Cauchy. Writing R for the sum of f_i over S and P,Q for the two
opposite projections, expansion gives

    Δ(S)=(|S|−1)|R|² − 8[PR,QR].

Let W be eight rows of C all missing x in A. Write z=t_x,
ε=8−∑_{i in W} t_i and Δ=Δ(W). We claim that

    ε + Δ/10 > 0.095     or     ε + 13z/100 + Δ/10 > 0.131.       (1)

These decimals and the bounds below denote exact rationals.

First, if any two W-rows have no common A-neighbour, the first
inequality holds. If any two have at least two common A-neighbours,
the second holds. For both implications the checker uses a single
Gram matrix of order 14, with indices starting at zero.

* Index 0 is ψ, indices 1 and 2 are the pair of row vectors, and
  3 is the sum of the six remaining W-rows.
* Indices 4 through 6 and 7 through 9 are their projections onto
  A and B respectively, in the same order.
* Index 10 is the sum H of the state-weighted vectors on all the
  common A-neighbours. Indices 11 and 12 are the projections of
  the two rows onto their span. Index 13 is f_x.

Use the state sums, row orthogonality and projection identities.
For example [4,5]=[11,12] using the indices for the corresponding
vectors, since only common neighbours contribute. The common
subspace is orthogonal to the B-projections of both rows by
triangle freedom. The vector f_x is orthogonal to all the rows in
W and to their A-projections. For the six remaining rows use
5|R|² ≥ 8[Π_A R,Π_B R] with R at index 3. In the first case H=0.
In the second, its squared norm is at least 2−z since apart from
x at most seven other A-events are omitted. The two certificates
contradict the negations of the respective strict inequalities.

Suppose (1) fails. Then every pair of W-rows shares **exactly one**
of the nine available A-events. Choose an A-event covering a
maximum number m of W-rows. We have m≥4 since nine triples cover
at most 27 of the 28 pairs. Every other available A-event sees at
most one of these m rows. If it sees b of the 8−m outside rows,
it covers at most b pairs across the partition. Using b≤1+binom(b,2)
and counting the outside pairs only once gives

    m(8−m) ≤ ∑ b ≤ 8 + binom(8−m,2).

This is impossible for m=4,5,6. If m=7 the last row needs seven
distinct neighbours to meet the other rows. A degree of at least
seven implies t_i≤2/3 by the sector bound of
[Theorem 3.17](04-support-structure.md), contrary to t_i≥1−ε≥0.905.
Indeed its neighbourhood mass M is at least 6 in these units and
t_i≤M(9−M)/(9+3M)≤2/3. If m=8 the other eight A-events can cover
at most eight incidences altogether. No row has degree one since
t_i>9/25 by the deficit bound, whereas an allowed single neighbour
is also an actual singleton and forces t_i≤9/25 by
[Proposition 3.83](13-pair-reduction.md). Thus all
eight rows have degree two, which gives t_i≤14/15 as in
[the three-row proof](35-three-hall.md). This would require
ε≥8/15. All cases give a contradiction, proving (1).

## 2. Applying the test

Now let D be the two specified C-neighbours of x, U the three
B-events x misses and W=C∖D. Both D-rows have all their actual
B-neighbours in U, so they cover U by
[two-row expansion](33-two-hall.md). If a D-row has only one
actual B-neighbour, the two actual neighbourhoods must be

    {1}, {2,3}     or     {1}, {1,2,3}.                           (2)

Use the actual support enlarged only by the specified edges at x.
For each case of (2) two certificates give

    1000 ε + 100 Δ < 95,       1000 ε + 130 z + 100 Δ < 131.

These contradict (1). Finally two full D-rows would have identical
neighbourhoods, excluded by [Proposition 3.14](04-support-structure.md).
This proves the theorem. ∎

## 3. What the local certificates use

Name the six vertices x, both rows of D and all of U as 0 through
5 respectively. At first form the Gram matrix on ψ, the six f_i,
their projections onto the other two contexts and the single-ray
projections P_j f_i for each ordered edge among them. Here P_j
projects onto the ray j. Drop a whole-context projection if its
support is confined to the named vertices, retaining its expression
as a sum of single-ray projections. The checker uses only inner
products of these vectors.

For each context in turn, mark one more vertex y outside the six
and group it according to its neighbours among the six. For y in
A any subset of D∪U containing no edge suffices as a possible group.
For y in B it sees x and no D-event. For y in C it sees some
subset of U. For each group take **sums**, over all y in that group,
of the Gram entries on the enlarged list. Use positive semidefiniteness
on the sublist obtained by omitting the single-ray projections
between two old vertices and the confined whole-context projections.
Entries outside the sublist are still available for linear identities.
Average over exchanging the last two U-labels, which preserves (2).
This is an average of relabellings of a putative realization with
no symmetry assumed.

The identities follow from orthogonality within contexts, the state
sums and projection self-adjointness and idempotence. A Gram entry
vanishes if the two supports are mutually orthogonal. In particular
on an allowed edge ij the projections of f_i and f_j onto the third
context have no common coordinate. For any vertex i its projections
onto the two opposite contexts are orthogonal. All projections are
taken before taking real parts.

In each group impose the cap, [Theorem 3.94a](19-small-probabilities.md)
in the form t_i≥3/44, and ∑_D t_i≥1, ∑_U t_i≥2 by the cap on their
complements. For y in A also t_x+t_y≥1. When y misses U it has
N_B(y)⊆N_B(x), so 5(t_x+t_y)≤8 by
[Proposition 3.92(b)](13-pair-reduction.md). For each context the
omitted rows S satisfy Δ(S)≥0, computed by subtracting the named
V_i from 3ψ. This applies with or without the additional vertex.

Finally sum over the groups in a context. Each old Gram entry
occurs as many times as there are choices for y. For entries against
an old vector use the following identities, putting the old vertices
of that context back into each sum. With T the context and j outside T,

    ∑_{i in T} f_i = ∑_{i in T} Π_K f_i = ψ,
    ∑_{i in T} P_i f_j = Π_T f_j,      ∑_{i in T} P_j f_i = f_j.

Here K is any other context. These tests use no other assumptions
on the unknown edges.

## Verification

Run the following command at the repository root.

    python -S search/degree30/verify_seven_leaf.py

The [checker](../search/degree30/verify_seven_leaf.py) uses the
[stored integers](../search/degree30/seven_leaf.json.gz) and the
standard-library verifier. Every ordinary local entry has modulus
at most one since projections contract and the state couplings
reduce to event masses or overlaps. The state paired with itself
is nine times the weight. A grouped entry sums over at most nine
choices of y, and the weight is the count, so every variable has
absolute value at most ten. In the order-14 matrices every vector
has squared norm at most nine. These bounds justify the residual
charges in the verifier.


For a separate check of the local equalities, run
`python -S search/degree30/audit_seven_leaf.py`. It substitutes
complex Hermitian examples with the required zero pattern and
row sums. They need no positivity and are not GHZ candidates.
