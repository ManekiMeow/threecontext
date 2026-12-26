# Five rows cannot be confined to five columns

**Theorem 3.93h (local expansion, computer-assisted).** Consider
three positive contexts A, B, C with |C|=10 and at least one of
|A|, |B| at most eleven. Use the actual support or any triangle-free
tripartite supergraph on the same contexts. If five members of C
each have at least three neighbours in B, their combined
neighbourhood in B has **at least six members**. The other five
members of C need no minimum degree. This holds over the reals
and the complex numbers in every dimension.

In particular, under the minimum of three neighbours on every
side in (10,10,10), there is **no (5,5) event**. Its five C-neighbours
would all be confined in B to its five non-neighbours. By
[Theorems 3.93e–f](25-projected-pairs.md), the only possible
total-degree-ten type is now (6,4), up to order.

## Proof

Suppose D consists of five such C-events whose B-neighbours
all lie in a fixed set U of five. Each row i in D misses a set
M_i of at most two elements of U. These five sets are distinct.
Indeed equal B-neighbourhoods would allow us to identify two
members of C while keeping the graph triangle-free. Replace their
state-weighted vectors by their sum as in
[Proposition 3.14](04-support-structure.md). The resulting nine-event
context would require both other contexts to have at least twelve
events by [Theorem 1.2](01-basic-bounds.md). This also works for
neighbourhoods taken in a supergraph.

The [four-partner proof](28-six-neighbours.md) extends as follows.
Take the Gram matrix G of ψ and the state-weighted vectors f of D
and U in that order, using nine times the real inner product.
Write 0 for the state index. We have

    G₀₀ = 9,     G₀ᵢ = Gᵢᵢ = 9p_i ≤ 1,
    ∑_{j in U∖M_i} Gᵢⱼ = Gᵢᵢ   for i in D.

The second identity uses the sum of all the B-vectors and
orthogonality to every B-event outside the indicated set.
Entries on missing pairs and on distinct members of either side
vanish.

Choose a symmetric integer matrix H of order eleven. Require
positive semidefiniteness on the following principal submatrices.

* D ∪ U, {0} ∪ D, and {0} ∪ U.
* For every nonempty T contained in some M_i, use
  {0} ∪ T ∪ {i in D with T ⊆ M_i}.

Then tr(HG) ≥ 0. Decompose the vectors into their projections
onto each ray in A and onto the orthogonal complement of the
span of A. The latter part has zero state column. For a ray of A
let T consist of the U-vectors with nonzero projection. If it
also sees i in D, triangle freedom gives T ⊆ M_i. Thus each
projected Gram is supported on one of the listed blocks and
contributes nonnegatively. Taking real parts preserves positivity
for these tests.

For each i in D choose H with a common value a_i at entries ij
for j in U∖M_i, and require

    Hᵢᵢ + 2H₀ᵢ + 2a_i ≤ −10⁶.

Expanding tr(HG), using the row-sum identity and the cap on U,
gives

    10⁶ · 9p(D) ≤ 9H₀₀ + ∑_{j in U} max(0,Hⱼⱼ + 2H₀ⱼ).

The right side is at most **3,921,501** for the matrices below.
But the remaining five C-events have probabilities at most 1/9,
so 9p(D) ≥ 4. This is a contradiction. ∎

## Exact replay

There are sixteen possible missing sets (one empty, five singletons,
ten pairs). Take five distinct sets without ordering the rows.
The 4,368 choices reduce to 81 under permutations of the five
columns. Only this local incidence pattern is needed, with no
enumeration of completions to a graph.

Run `python -S search/five_neighbours.py`. The
[checker](../search/five_neighbours.py) constructs these orbits,
verifies the integer coefficients and checks the indicated principal
submatrices by positive pivots and scaled Schur complements. The
[matrices](../search/five_neighbours.json) are sufficient for replay.
The optional [generator](../search/generate_five_neighbours.py) uses
CVXPY and Clarabel to propose new matrices.

## A consequence at a (6,4) event

Use the notation of [Theorem 3.93g](28-six-neighbours.md) with
m=4. Each C-event outside D must have at least **two** neighbours
in N_B(x). In fact D already sees only U, so a fifth row with
at most one neighbour outside U would contradict the theorem.
