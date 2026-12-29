# At most three low rows in either direction

**Theorem 3.93aj (integer certificates).** Between two positive
ten-event contexts C and B, **at least seven rows of C see three or
more columns of B**. This holds in every dimension over ℝ or ℂ with
no size restriction on A, including for triangle-free extensions
of the actual support.

A singleton is covered by [Theorem 3.93w](45-leaf-edge.md).
Suppose four rows of C have side degree two. By
[Theorem 3.93ah](68-path-four.md) their pairs are disjoint.
Label the columns 1,…,10, with four pairs {1,2}, {3,4}, {5,6},
{7,8}, leaving 9 and 10. Every one of the six remaining rows sees

* at most one column of each pair by [Theorem 3.93ag](61-four-antichain.md),
* at least three columns by [Theorem 3.93ad](56-five-low.md).

## 1. Fixing one more row

Classify a remaining row by the number k of pairs it meets and
the number h of contacts on columns 9 and 10. There are nine types.
Fix one row w of a given type and keep it throughout the test.
Relabel so w sees the first column of each of the first k pairs
and the first h unpaired columns. This changes the averaging
argument of [the two-path proof](57-two-paths.md) in two ways.
There are now five choices for the marked row v, and all ten
columns are displayed. Thus even a *single* row of the type
under test suffices to obtain the contradiction.

Use the following order. A mask is a set of B-contacts of v, with
bit j−1 for column j. The middle column gives the mask for w.
In each test discard the already excluded types of v, except
that the third test keeps (4,0). Also discard the mask identical
to that of w. Indeed if the two rows had identical B-neighbourhoods,
merging their state-weighted vectors by addition would preserve
triangle freedom, as any neighbour of either in A is orthogonal
to the whole common B-neighbourhood. This would give positive
contexts of sizes nine and ten, contrary to [Theorem 1.2](01-basic-bounds.md).

| (k,h) for w | Mask for w | Masks for v up to symmetry |
|---|---:|---:|
| (1,2) | 769 | 23 |
| (4,0) | 85  | 32 |
| (2,2) | 773 | 35 |
| (4,2) | 853 | 24 |
| (4,1) | 341 | 31 |
| (3,2) | 789 | 25 |
| (3,0) | 21  | 18 |
| (2,1) | 261 | 21 |
| (3,1) | 277 | 13 |

## 2. Gram constraints

Write I for the five fixed C-rows, including w. The group Γ
permutes the four pairs, swapping endpoints and the two unpaired
columns as desired, subject to preserving w's mask. It acts
simultaneously on the four degree-two rows. Use the least mask
in each orbit for v. Average uniformly over **all** labellings
sending the contacts of v to this mask. Sum the resulting matrices
over v with that mask and divide by five. In particular a matrix
for one mask is invariant under the subgroup preserving it.

For each mask M take the [forest Gram](37-forest.md) on I, v
and all of B. Write f_i for the state-weighted vector, P_i for
its projection on A and T_i for the projection on B or C across
the pair. Use [a,b]=9 Re ⟨a,b⟩ and t_i=|f_i|², taking all
projections before real parts. Use the six row equations, the
three sums of f_j, P_j, T_j over B, each equal to ψ, and

    t_i ≤ 1,   t_i ≤ 14/15 on the four degree-two rows,
    5|ψ|² − 13∑_{i∈I∪{v}} t_i + 8∑_{i≠j∈I∪{v}} [P_i,T_j] ≤ 0.

The last line is the variance inequality on the four omitted
rows. The 14/15 cap is the [sector bound](35-three-hall.md).
The state entries of these matrices G_M sum to nine.
As in the two-path proof, sum the inner products of

    5 f_v + ∑_{i∈I} f_i − ψ

and its two projections with ψ and each Γ-orbit sum of fixed
labels. Each result vanishes upon summing over M.

## 3. Projecting back on C

Use exactly the projected tests in §§2–3 of the two-path proof,
with the fixed set I. The labels are ψ, f_j and P_j for all
columns, P_i and T_i for i in I. In the matrix H_M after projection
onto v, f_j vanishes on a miss, P_j on a contact, and T_i if
the rows have disjoint masks. Each column list sums to the projected
state. Use the four energy bounds from that proof, valid for
these complete lists as well. After summing over Γ let

    G = ∑_{g,M} gG_M,    H = 5∑_{g,M} gH_M.

Each fixed row i contributes a matrix H_i, the sum over Γ of
its projected Gram in the corresponding labellings. Use the same
zero rules and column sums. The state row comes from the f_i row
of G. With K=H+∑ H_i, require K(f_j,a)=G(T_j,a) for each column
j and label a, and the restriction of G−K to the P and T labels
is positive semidefinite.

Only necessary restrictions of the positive semidefinite tests
are used. In each projected matrix drop one surviving term of
each column sum. In G−K omit P₁₀. In G_M use orbit sums of labels
under the subgroup fixing M, dropping the sums containing a label
of column 10. Also use differences from the first label within
each orbit. Keep the resulting tests separately and split off
blocks when all cross entries vanish.

## 4. Integer verification

The [checker](../search/degree30/verify_disjoint_four.py) verifies
[nine integer certificates](../search/degree30/disjoint_four.json.gz).
Each is a sum of squares plus weighted scalar inequalities and
equations. Its constant plus a bound on the remaining coefficients
is strictly negative. To bound the error, let μ_M be the fraction
of choices of v of mask M. Each G_M or H_M entry has modulus at most
μ_M, except the state entry of G_M which equals 9μ_M. Indeed the
non-state labels have squared norms at most one, state pairings
in G_M are masses, and the projected state is f_v. Hence one can
take the **maximum** weighted error over masks, since ∑μ_M=1.
Add the absolute errors for all other variables, the entries of
H_i divided by |Γ|, each of modulus at most one. This excludes
every possible type of w. ∎

    python -S search/degree30/verify_disjoint_four.py
    python search/degree30/audit_disjoint_four.py

The second command checks the linear identities numerically on
indefinite Hermitian examples. It is an independent diagnostic.
The proof uses integer arithmetic throughout.

## Consequences

Every such pair has **at least 28 edges**. A singleton forces this
by Theorem 3.93w. Otherwise three degree-two rows and seven
remaining rows of degree at least three give 27 as a lower bound,
with equality requiring (2³,3⁷) on both sides. This contradicts
[Proposition 3.22c](24-reflected-profiles.md), since the actual
support would have maximum degree at most three and a singleton
in it would already give at least 28 edges.

At 28 edges each degree sequence is (1,3⁹), (2²,3⁸) or (2³,3⁶,4).
At least one must be (2³,3⁶,4) by
[Theorem 3.22e](26-reflected-flows.md). Thus even a one-sided
exclusion of three degree-two rows would raise the edge floor to 29.

The two directions separately now give another proof that
at least four events of each context in (10,10,10) have
both side degrees at least three. In a context containing
a singleton [Theorem 3.93x](46-deficit.md) already gives seven.
