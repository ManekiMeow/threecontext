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

## Independent check on complex data

The [identity test](../search/degree30/audit_minimum.py) constructs
an irregular triangle-free graph with a (6,4) event and assigns
Gaussian-integer entries to a Hermitian form with the correct row
and column sums. The form is indefinite. This example tests the
equations and the construction of the Gram matrices. It cannot represent a
quantum realization. Use

    python -S search/degree30/audit_minimum.py

The test computes the averages directly over labelled events,
clearing denominators before taking projections. It observes 199
profiles and fills all 50,379 variable slots, 4,273 of them nonzero.
It checks all 18,304 equations and compares all 26 grouped matrices
and 5,015 edge and split matrices to direct calculations. This
exercises the complex projection formulas and the relabelling of
profiles independently of the numerical optimizer.

## Exact positive controls on H33 and a refinement

Run the [positive controls](../search/degree30/audit_h33.py) with
Python 3.10+ and the standard library.

    python -S search/degree30/audit_h33.py

The test substitutes physical realizations into the shared
[exchange and profile equations](23-degree-moments.md) and
[projection equations](25-projected-pairs.md) of §§1–3. It checks
the scalar inequalities and every PSD block by integer arithmetic,
including the full grouped matrices before taking principal submatrices.
It also recomputes those matrices directly from the labelled vectors.

For [H33](../H33/README.md), take G to be 72 times the Gram matrix of
the state-weighted vectors f. The diagonal is 8 on points and 6 on
lines. Point-line incidences have entry 2 and distinct parallel lines
from B and C have entry 3. All other off-diagonal entries vanish.
The checker verifies positive semidefiniteness, rank 20, orthogonality
within contexts, triangle freedom and the equality of each context's
column sum with the diagonal vector. This last test in a PSD Gram
ensures the three context sums are identical.

A second control exercises unequal probabilities and **minimum side
degree three**. To split f into two events, use

    αf + √(α(1−α))u,     (1−α)f − √(α(1−α))u,

where u is a fresh orthogonal vector with the norm of f. These vectors
are orthogonal and sum to f. Split one point with α=1/16. In each
parallel class split two lines on each side in half, and split one
more line in C in half. Every line now has at least three partners
among the opposite lines. The result has sizes (10,20,21), rank 38,
and minimum probability 1/144.

| Sizes | Low events | Observed profiles | Scalar equations | Inequalities | PSD blocks |
|---|---:|---:|---:|---:|---:|
| (9,12,12) | 24 | 24 | 7,125 | 2,155 | 62 |
| (10,20,21) | 0 | 404 | 63,803 | 15,351 | 1,174 |

Counts include all six orders of the contexts and may include redundant
equations. The orders share one moment table with **fixed physical
colours**. A partner in a context of size n has n−δ choices,
with δ=1 in the first root’s context and zero otherwise. Counting through
an intermediate event in the third colour uses the edge table in the
exchanged order. The normalization of marks stays 10 times the inner
product, independently of context sizes.

The function `audit(sizes, G)` accepts an integer matrix G proportional
to a real state-weighted Gram, with the three contexts contiguous.
It keeps the observed profiles, computes marked moments by summing
over all ordered samples without replacement, and checks the
reverse-degree contributions individually.
The available-subset bound uses the actual reverse degrees and applies
only when the corresponding lists are distinct. Splitting events can
create identical lists. The (10,10,10) degree restrictions, 1/132
probability floor and length-three path hypothesis are omitted here.
These checks validate the shared identities on two witnesses. They
do not establish the correctness of all size-specific exclusions.

## A smaller proof using reflection

This third proof of Theorem 3.93j uses neither the 1/132 lower
bound nor a split by reverse degree. It works over either field.
The only combinatorial input to the calculation is established below.

### Elementary reductions

Write S_i for the sum of f_v over all neighbours of i in the other
two contexts. These neighbours are mutually orthogonal. Since the
vectors in each context sum to ψ and non-neighbours in other contexts
are orthogonal to i, we have

    ‖S_i‖² = ⟨ψ,S_i⟩,       ⟨f_i,S_i⟩ = 2p_i,
    R_i = 2S_i − ψ − 3f_i,  ‖R_i‖² = 1 − 9p_i.

Thus p_i ≤ 1/9. If one context A has only nine positive events,
each satisfies 3f_i = 2S_i − ψ. For v outside A adjacent to i
this gives ⟨f_i,f_v⟩ = p_v/3. Summing over i shows that each
positive v sees exactly three of the nine positive events. For
distinct i,j of the nine, 2⟨S_i, f_j⟩ = p_j gives

    ∑_{v seeing both i,j} p_v = 1/6.

Each pair therefore requires at least two positive witnesses.
There must be at least 72 pair incidences, whereas twenty outside
events supply at most 60. Thus all thirty events have positive
probability. The argument permits edges with zero inner product.

In particular any two events in a context are joined by a three-step
path through the other contexts. Otherwise replacing both vectors
by their sum and taking the union of their lists would preserve
triangle freedom, violating the nine-event count. Hence the lists
are distinct on each side. Also p_i ≤ ‖ψ − S_i‖² = 1 − ‖S_i‖²
by Cauchy–Schwarz. The non-neighbours of i in the other two
contexts have total probability at least 1+p_i, requiring ten
or more events. This proves the total-degree bound ten. For any
same-context partner j sharing no neighbour with i, Bessel applied
to R_i gives p_j ≤ 1−9p_i, since ⟨R_i,f_j⟩ = −p_j.

Suppose all side degrees are at least three. Pass to any maximal
triangle-free tripartite extension, preserving this assumption.
The argument in §1 now gives maximum side degree six and the same
available-subset bound. In addition every missing cross edge has a
common neighbour. For i,j in A the existence of a private B-neighbour
of i is equivalent to the existence of a private C-neighbour of j.
Indeed the missing edge between j and that B-neighbour must have
a common C-neighbour, which cannot see i. The converse follows by
interchange. Use both directions with i,j reversed as well.

### The extra Gram matrices

Use [the exchange equations](23-degree-moments.md) and
[the projected equations](25-projected-pairs.md), replacing all
lower mass bounds by zero. In the through-cell equations sum over
all reverse degrees before equating the two sides. In each grouped
Gram matrix of the second proof combine the partners by their two
common counts and adjacency. All these operations preserve necessity.

For each ordered degree of i in A take the five leading vectors

    f_i, S_B(i), S_C(i), Π_B f_i, Π_C f_i.

Reflect **all five** through the span of C by 2Π_C − I.
Append the unreflected sums of the A-partners f_j grouped by the two
common counts with i. Append f_i itself separately. The leading
Gram matrix is unchanged by the common reflection. For each
leading vector v, its entry against a partner uses

    [v, 2Π_C f_j − f_j] = 2[v, Π_C f_j] − [v, f_j].

Both terms are known from the original profile. For the final f_i,
use the fifth and first columns of the leading matrix. Thus there
are thirteen additional PSD conditions with **no new variables**.
All entries are multiplied by the degree indicator before averaging.

### Integer verification

Run the [checker](../search/degree30/verify_reflected_minimum.py)
on the [stored certificate](../search/degree30/reflected_minimum.json.gz).

    python -S search/degree30/verify_reflected_minimum.py

There are 14,727 variables and 791 PSD blocks. With the same
profile-weighted error bounds as above this gives

    0 ≤ 9 × weighted sum
      ≤ −89996794150541092072503902208 + 5118747518770233343812193590
      = −84878046631770858728691708618 < 0.

This proves the same minimum-degree conclusion with no dependence
on the small-probability theorem or the singleton exclusions. ∎
