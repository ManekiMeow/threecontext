# A direct proof of the minimum side degree theorem

**Second proof of [Theorem 3.93j](30-six-four.md#5-the-minimum-degree-conclusion).**
Suppose a triangle-free tripartite graph on three ten-event contexts
contains a GHZ support. If every event has at least three neighbours
in each other context, a single averaged Gram certificate gives a
contradiction. This proof bypasses the total-degree-ten theorem and
the local case analysis of the (5,5) and (6,4) types.

## Which pairs of neighbourhoods can occur?

Each event has total degree at most ten by
[Theorem 3.19](04-support-structure.md). The degree into an individual
context is at most six. For if x in A sees seven or more in B, every
C-neighbour of x must see a subset of the remaining at most three
members of B. This contradicts the minimum degree or the distinctness
of those subsets by Proposition 3.14. Both arguments hold in the
supergraph. For the latter, every three-step path between two
same-context vertices survives and needs a neighbour of just one of
them on each side.

Use all thirteen ordered types (a,b) with 3 ≤ a,b ≤ 6 and a+b ≤ 10.
Two simple restrictions are important when working with pairs.

1. For i,j in A let s be the size of the **union** of their
   B-neighbourhoods and m the number of common C-neighbours.
   All m must see different subsets of the same 10−s available
   members of B. Hence

       m ≤ ∑_{k=3}^{10−s} binom(10−s,k).

   In particular the bound is zero at s≥8 and one at s=7.
   Use it also with B,C exchanged. Discard violating profiles
   before forming the Gram matrices. This is compatible with every
   relabelling used to identify profiles.

2. For i in A and j in B sharing a neighbour z in C, let a be
   the number of B-neighbours of i. Then z sees at most 10−a
   members of B. In the split by reverse degree k in
   [§3 of the projection argument](25-projected-pairs.md#3-counting-through-an-intermediate-event)
   keep only k ≤ 10−a. Indeed the roots are nonadjacent, so
   a is exactly the first root's private cell size in B. The
   other contributions in the split vanish.

## One integer inequality

Apply the [four-vertex exchange and matching equations](23-degree-moments.md)
with no edge floor and the [projection constraints](25-projected-pairs.md)
of §§1–3, using the restrictions above. In the two grouped Gram
matrices per degree type keep principal submatrices by deleting the
state and, for same-context partners, the final copy of the first
root. Keep the sum equations. These deletions require no rank or
nondegeneracy assumption.

The [checker](../search/degree30/verify_minimum.py) constructs
50,379 variables and 5,797 positive semidefinite blocks. The bounds
of [§5](25-projected-pairs.md#5-allowing-degree-five-on-either-side)
apply unchanged, since they use the actual cell sizes, and the total
squared norm of an entire context in those units is ten.
The [integer certificate](../search/degree30/minimum.json.gz)
then gives

    0 ≤ 9 × weighted sum
      ≤ −899946215508819135069 + 88935880060489261040
      = −811010335448329874029 < 0.

As with the previous proof, arbitrary positive probabilities are
allowed and the conclusion holds for real or complex rays in all
dimensions. ∎

Run the following command at the repository root with Python 3.10+.

    python -S search/degree30/verify_minimum.py

For optional numerical regeneration, use the same common additive
relaxation as in [generate_projections.py](../search/degree30/generate_projections.py)
with `verify_minimum.problem()` and `verify_wide.verify`. Discovery
used Clarabel 0.11.1, the QDLDL solver, absolute gap and feasibility
tolerances of 10⁻¹¹ and up to 25 refinement iterations. The proof
requires only the stored integers and the standard-library checker.
