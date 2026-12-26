# The four available partners opposite a degree-six event

**Theorem 3.93g (small integer certificates).** Suppose every side
degree in a (10,10,10) realization is at least three. As in
[Theorems 3.93e–f](25-projected-pairs.md), degrees and neighbourhoods
can be taken in any triangle-free tripartite supergraph of the support
satisfying this minimum. Work over either field in any dimension.

Let x in A have six neighbours in B. Set U=B∖N_B(x), D=N_C(x).
Write m=|D| and p(D) for the total probability of D. Then

* If m=4, the incidence graph on D and U is K₄,₄ minus a perfect
  matching. Each missing pair has a **common neighbour in A in the
  actual support**. This gives four distinct witnesses, all different
  from x. Moreover 3 < 9p(D) < 3.23.
* If m=3, we have 2 < 9p(D) < 2.59. If any row of D sees all four
  members of U then 9p(D) < 2.06. The same stronger bound holds
  if one of the missing pairs has no common actual neighbour in A.

In particular the six or seven C-events outside D carry almost all
their allowed probability in the first case or in the stronger
three-row case. Their total deficit from the cap, in units of 1/9,
is less than 0.23 or 0.06 respectively.

## Reduction to four small matrices

By Theorems 3.19 and 3.93e and its proof we need only m=3,4.
Every neighbour in B of a member of D lies in U. Thus each D-row
misses at most one member of U. Two rows cannot miss the same
member, or both be full, by the length-three path property of
Proposition 3.14. Indeed a path between them via A and B would
require a B-neighbour of just one of them. Hence, after labelling,
the only missing entries of D × U are (i,i) for 1 ≤ i ≤ h,
where h=m−1 or m.

Here is an inequality that uses this pattern alone. It suffices that
the indicated edges are allowed, with no actual D–B edges outside
them, and that endpoints of each allowed edge have no common
actual neighbour in A. This weaker formulation also lets us fill
one missing entry if its endpoints have no common actual neighbour.

Use the real part of the Gram matrix G of the following vectors,
scaling all inner products by nine,

    ψ,  (f_i : i in D),  (f_j : j in U),     f_i = √p_i g_i.

Here the unit rays are phased so that each context sums to ψ with
the given amplitudes. We have G₀₀=9, G₀ᵢ=Gᵢᵢ=9p_i, and for i in D,

    ∑_{j allowed in row i} Gᵢⱼ = Gᵢᵢ.

All off-diagonal entries within each side vanish. For a real
symmetric matrix H require its principal blocks on the following
index sets to be positive semidefinite.

    D ∪ U,     {0} ∪ D,     {0} ∪ U,     {0, i, m+i} (1 ≤ i ≤ h).

Indices for U run from m+1 to m+4. Then tr(HG) ≥ 0. To see this,
project onto the orthogonal complement of the span of A, where ψ
vanishes, and separately onto each ray of A. On such a ray the
nonzero projections from D and U either come from only one side
or form a missing pair. Thus each projected Gram contributes
nonnegatively. This argument also applies to complex projections.

Choose H with constant value a_i on the allowed entries of each row
i across to U and

    Hᵢᵢ + 2H₀ᵢ + 2a_i ≤ −10⁶   (i in D).

Expansion and the probability cap on U give

    10⁶ · 9p(D) ≤ 9H₀₀ + ∑_{j in U} max(0,Hⱼⱼ + 2H₀ⱼ).

The [four matrices](../search/six_neighbours.json) have order eight
or nine. Run [the checker](../search/six_neighbours.py) with
`python -S search/six_neighbours.py`. It verifies positive pivots by
integer Schur complements and all coefficient conditions. The right
sides are exact.

| m | h | Upper bound on 10⁶ · 9p(D) |
|---|---|---|
| 3 | 2 | 2,058,667 |
| 3 | 3 | 2,588,385 |
| 4 | 3 | 2,656,593 |
| 4 | 4 | 3,228,212 |

Since each event outside D has probability strictly below 1/9
(Corollary 3.2), 9p(D)>m−1. This eliminates (4,3). With h=m,
filling any missing entry without a common actual neighbour in A
would give the h=m−1 bound. For m=4 this is impossible, so each
missing pair has a witness. One witness cannot serve two pairs by
the allowed cross edges, and x has no neighbour in U. ∎
