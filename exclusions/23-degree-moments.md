# Averaging over pairs with prescribed common-neighbour counts

**Theorem 3.93c (computer-assisted).** Suppose every event of a
(10,10,10) three-context GHZ realization has either three or four
neighbours in *each* of the other contexts. Then the support has **at
most 103 edges**. In particular at least four events have degree three
on both sides, and the pattern with one three and one four at every
event is impossible. The result holds over ℝ or ℂ in any dimension
with arbitrary positive probabilities.

In fact the edge bound applies to **any triangle-free tripartite
supergraph** of the support with the prescribed degree range. An added
edge is allowed to have zero overlap. Thus an attempt to complete a
support to such a supergraph can also give an obstruction.

To see the degree consequence, let n₃₃,n₄₄ count the events of the
two equal-degree types. Twice the edge count is 210−n₃₃+n₄₄,
so n₃₃ ≥ n₄₄+4. The proof bounds a sum over all three pairs of
contexts. It does not bound each of their edge counts by 103/3.

## 1. Quantities averaged

Use f_i=√p_i g_i for the rephased event vectors. They sum to ψ in
each context. Write X_ij=10 Re ⟨f_i,f_j⟩. This real Gram matrix is
positive semidefinite even in the complex case. It vanishes on
distinct nonadjacent pairs, X_ii=10p_i, and ∑_{j in B} X_ij=X_ii for
each context B. By Lemma 1.1 and Theorem 3.94a, 1/132 ≤ p_i ≤ 1/9.

Choose a uniform naming of the three contexts by 0,1,2. Given a list
of at most four colours, choose a uniform ordered sample of distinct
events of those colours, without replacement within each context.
Use three kinds of moments for the **induced** edge pattern E on this list.

* The unmarked moment is the probability of E.
* A vertex mark i gives the expectation of X_ii times the indicator of E.
* An edge mark ij gives the expectation of X_ij times the same indicator.

These are unnormalized averages. A pattern of probability zero
contributes zero. Relabelling vertices or renaming contexts preserves
the corresponding moments. This imposes no symmetry on the support.

In [the model](../search/degree30/model.py), `exchange` sums each
moment over all ways of adding one new vertex of a fixed colour.
Edges within a colour and triangles are forbidden. For marks on the
new vertex, subtract the already sampled contributions from ∑10p_j=10
or ∑ X_ij=X_ii and divide by the number of unsampled choices in that
colour. These are linear equations. Add the probability bounds and
2|X_ij| ≤ X_ii+X_jj with each indicator. If there are at least 104
edges then the unmarked moment of the edge on colours 0,1 is at
least 104/300.

## 2. Two roots and their neighbourhoods

Take two ordered roots i,j in the same context or in distinct contexts.
Fix their adjacency status. Each colour outside the two sampled
vertices has three relevant cells of events, adjacent to i only, to j
only, or to both. Call their sizes the **profile**. It records the
degrees and the common-neighbour counts, separately by colour.
For degrees l,r into the unsampled part of a colour, the entries are
(l−m,r−m,m) with 0 ≤ m ≤ min(l,r), bounded in sum by the remaining
size of that colour. Adjacent roots require m=0. This specifies the
entire range used in `build`, without generating any 30-vertex graphs.

For each profile take the real Gram matrix of
ψ, f_i, f_j and the sums of f_v in its nonempty cells. Multiply by
ten and by the profile indicator (including root adjacency), then
average. The resulting block is PSD. The entry of a cell sum against
ψ is its squared norm before scaling. Two cells are orthogonal if
they lie in the same context or share an adjacent root. A root is
orthogonal to any cell outside its neighbourhood. This gives
`profile` in the model. The same probability bounds apply to the
mass of each cell and of the unused part of each context, including
the case where that part is empty.

The matrices must be consistent with **one** table of moments from
§1. Each entry expands into a sum on at most four sampled vertices.
For example a root against a cell uses one additional vertex, with
multiplier the number of unsampled events of its colour. A cross
term between cells in distinct colours uses two such multipliers.
Only the edge between those additional vertices contributes, since
a nonedge carries X=0. Sum each entry over profiles, also multiplying
by any product of up to two cell sizes for a root entry or one for
a three-vertex entry. For each factor, its selected event can be a
previously chosen nonroot in the cell, or a fresh vertex. In the
latter case sum over all compatible extensions and multiply by the
number of choices remaining. The functions `match` and `product_moment`
implement these linear identities. In particular products of cell
sizes allow repeated selections.

## 3. Coupling the nine partners of a root

Fix i in context 0 with prescribed degrees into 1 and 2. Start a new
Gram block with the four vectors ψ, f_i and the two sums of f_v over
its neighbours in 1 and 2. For every same-context profile T add

    y_T = ∑_{j≠i in context 0 with pair profile T} f_j.

Include f_i again as a singleton. The y_T and the singleton are
mutually orthogonal. Their squared norms are sums of the corresponding
probabilities. Take ten times the real Gram, multiply by the indicator
of the prescribed degrees of i, and average. The leading 4 × 4 part
is obtained by summing the same-context profile matrices after
combining cells into the two neighbourhoods of i. The entries of y_T
against these four vectors and its squared norm are **nine times**
the corresponding two-root averages. Indeed j was sampled uniformly
among the nine choices other than i. Thus `bessel` gives one further
PSD constraint for each ordered degree type using only existing
variables. This retains the simultaneous projection constraint that
is lost when considering the partners individually.

## 4. Integer certificate

From the repository root run

    python search/degree30/verify.py

[The verifier](../search/degree30/verify.py) needs Python 3.10+ and
only the standard library. It rebuilds 5,897 variables and 377 PSD
blocks. The [certificate](../search/degree30/dual.json) gives integer
multipliers for equations and inequalities, and integer triangular
factors L for the PSD multipliers LLᵀ. Consequently the sum it forms
is nonnegative for any realization. Every variable except the fixed
one has absolute value at most ten, by Cauchy–Schwarz for the Gram
entries of vectors of norm at most one before scaling. With constant
coefficient c and remaining coefficients a_i the checker obtains

    0 ≤ weighted sum ≤ c + 10 ∑ |a_i|
      = −99999989710948530176 + 2403016273831655730 < 0.

This proves the exclusion. No solver status or floating-point
eigenvalue is needed for verification. The optional
[generator](../search/degree30/generate.py) uses Clarabel, NumPy and
SciPy to propose a certificate, checks it before writing and may
produce different integers on different systems. ∎

**Scope.** The proof allows highly irregular weights within the
stated degree range. It leaves the sparser profiles and supports with
other degrees open unless a forbidden completion exists.
