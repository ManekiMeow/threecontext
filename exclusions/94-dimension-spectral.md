# Spectral constraints from three complementary pairs of subspaces

**Theorem 3.48a (spectral majorization).** Let A, B, C be three
nine-dimensional subspaces of an eighteen-dimensional inner product
space W, any two of them complementary. Write P for orthogonal
projection with the indicated subscript and set

    E = P_A + P_B + P_C − (3/2)I.

List the magnitudes of its negative eigenvalues as u, and its positive
eigenvalues as v, both decreasing and padded with zeros. Their sums
coincide since tr E = 0. For every k ≥ 1,

    ∑_{i≤k} u_i ≤ ∑_{i≤3k} v_i,        ∑_{i≤k} v_i ≤ ∑_{i≤3k} u_i.       (1)

## 1. A four-dimensional subspace through every direction

Write W = A ⊕ B algebraically. Then C is the graph of a linear
isomorphism L from A onto B. Let D be any k-dimensional subspace
of W with 1 ≤ k ≤ 4. There is a 2k-dimensional subspace U of A
containing the two coordinate images of D, the second pulled back via L.
Put V = U ⊕ LU. This 4k-dimensional subspace contains D and meets
each of A, B, C in dimension 2k. Thus

    tr(P_V E) = ∑_{X=A,B,C} tr(P_V P_X) − (3/2)·4k ≥ 0.

For k ≤ 4, take D to be the span of eigenvectors for the first k
negative eigenvalues, if present. The trace of E on the orthogonal
complement of D within V is at least their sum of magnitudes.
The Ky Fan maximum principle bounds this trace by the sum of the 3k
largest eigenvalues, hence by the first right side of (1). For k ≥ 5
with k negative eigenvalues present, there are at most 18−k ≤ 3k
positive eigenvalues. For k larger than the number of negative
eigenvalues use the inequality at that number. The three orthogonal
complements of A, B, C within W are also pairwise complementary and
give the operator −E. This proves the reverse comparison. ∎

Write U_j = ∑ u_i^j and V_j = ∑ v_i^j. For j = 2,3 we have

    U_j ≤ 3^(j−1) V_j,            V_j ≤ 3^(j−1) U_j.                       (2)

To see this, group v into successive triples and take their sums w_i.
Equation (1) means that u is majorized by w. Hence U_j ≤ ∑ w_i^j by
convexity, and the bound follows by convexity within each triple.
The reverse inequality follows by symmetry.

## 2. Application in dimension nineteen

**Corollary 3.48b (frame spectrum and energy).** Suppose a positive
three-context GHZ realization spans dimension 19. Let F be the sum of
the three context projections, W the orthogonal complement of the state,
and E = F − (3/2)I on W. Then

* Every eigenvalue of F on W belongs to **[3/4, 41/20)**. At most one is at most 1.
* The total squared defect satisfies **45/112 ≤ tr E² ≤ 3/4**.
* The sum of the three pairwise projection overlaps satisfies

      199/20 < ∑_{X<Y} tr(Π_X Π_Y) ≤ 81/8.

These are unweighted overlaps, counting each unordered pair of contexts
once and including the common state in each. The proof works over the
real or complex numbers. It uses no assumptions about degree patterns.

By [Theorem 1.6](02-projection-bound.md) the contexts have sizes (10,10,10).
Write A, B, C for their reduced subspaces in W. Each has dimension nine,
and any two are complementary by [Lemma 3.5 and Theorem 3.7](03-dimension-19.md).
Thus (1) and (2) apply. The [trace identity](01-basic-bounds.md) on W gives

    ∑_{λ in spec E} p(λ) = 3/4,      p(x) = (3/2+x)x².                   (3)

All terms are nonnegative since −3/2 ≤ λ ≤ 3/2. For any negative
eigenvalue −a the top three positive magnitudes sum to at least a
by (1) at k=1. By convexity on the nonnegative axis,

    3/4 ≥ p(−a) + 3p(a/3) = 2a² − (8/9)a³.

Here zeros used for padding contribute zero. This last polynomial
increases on [0,3/2], and equals 3/4 at a=3/4. Hence a ≤ 3/4.
If two magnitudes were at least 1/2, then the first six positive
magnitudes would sum to at least 1 by (1). On [1/2,3/4] we have
p(−a) ≥ 1/4. Thus (3) would give

    3/4 ≥ 2(1/4) + 6p(1/6) = 7/9,

a contradiction.

For a positive eigenvalue b we first have b < 3/5 by (3) alone.
Although p is not convex on the entire negative interval, its tangent
at t=−b/3 is a supporting line there, since

    p(x) − p(t) − p′(t)(x−t) = (x−t)² (x+3/2+2t) ≥ 0

for x ≥ −3/4. Also p′(t) < 0. The three largest negative magnitudes
sum to at least b by (1). Applying the tangent inequality at the three
corresponding signed values (padding with zeros) gives

    3/4 ≥ p(b) + 3p(−b/3) = 2b² + (8/9)b³.

The right side exceeds 3/4 at 11/20. This proves the claimed spectral
interval.

## 3. Projection energy

Put T = tr E² = U_2 + V_2. By (2), U_2 and V_2 are each at most
3T/4. We obtain

    U_3 − V_3 ≤ (8/9)U_3 ≤ (8/9)(3/4)U_2 ≤ T/2,
    V_3 − U_3 ≤ (8/9)V_3 ≤ (8/9)(11/20)V_2 ≤ 11T/30.

By (3), T ≤ 3/4 ≤ (28/15)T, so T ≥ 45/112 > 2/5.
Finally tr F² = 9 + 18(9/4) + T also equals 30 plus twice the sum
of the three pair overlaps. This gives the last bound. ∎

## 4. A dimension-free independent set bound

**Proposition 3.48c.** In any positive (10,10,10) realization, the
independence number of the nonorthogonality graph is at most **11**.
An independent set of size 11 meets each context in two through seven
events, has probability greater than 8/9 and leaves total deficit
at most one outside it.

Indeed let K be independent and put p(K) = ∑_{i∈K} p_i. The events
in K are mutually orthogonal, so p(K) ≤ 1, while all thirty events
together have probability three. By [Corollary 3.2](03-dimension-19.md)
every deficit 1 − 9p_i is strictly positive. Thus

    0 < ∑_{i∉K} (1 − 9p_i) = 3 − |K| + 9p(K) ≤ 12 − |K|.

This gives all claims except the distribution over contexts. By the
[perfect matching bound](04-support-structure.md), any two contexts
together contain at most ten events of K. If |K| = 11 and a context
contains just one, the other two must contribute ten together.
[Strict expansion](32-middle-hall.md) for sets of sizes two through
eight (see also [the two-row case](33-two-hall.md) and [the triple case](35-three-hall.md)) forces the split
9+1. Each of the two single events then sees at most one neighbour
in the nine-event side's context. This contradicts
[the global singleton bound](88-converging.md).
All three counts are therefore at least two, hence at most seven. ∎

In dimension 19 the size-11 case would also force tr E² ≥ 1/2.
Indeed ∑_{i∈K} ‖Eg_i‖² = (11 − 9p(K))/4 ≥ 1/2 by Lemma 1.1,
with E extended by zero on the state. The independent set bound
also applies to any graph obtained by adding edges between contexts.
