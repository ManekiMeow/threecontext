# A singleton forces all nine other rows into the range three to five

**Theorem 3.116ag (integer certificates).** Suppose x in C sees
only b in B in a (10,10,10) realization.

* **Every other event in C has three to five neighbours in each
  of A and B.**
* **Every event in B has at most five neighbours in C.**
* If b sees three events in C, any event α in A seeing six in C
  sees exactly two in B.

These conclusions hold over ℝ or ℂ in all dimensions, on the actual
support and in every triangle-free extension satisfying the hypotheses.
Thus a second low event in a maximal extension would have to belong
to **another context**.

## 1. Completing the lists

Set J=N_A(b), H=A∖J, D=B∖{b}. Join x to all of H and join b to
every row missing J. These operations are compatible and preserve
triangle freedom. Put S=N_C(b)∖{x} and R=C∖({x}∪S) after these
additions. Thus every row of R meets J. Write n=|S| and h=|H|.
By [Theorems 3.116ab](86-four-shape.md) and
[3.116ae](89-three-five.md) [Theorem 3.116p](67-no-eight.md) and [Proposition 3.116c](36-leaf.md)
the possibilities are

    (n,h) = (1,4), (1,5), (1,6), (1,7), (2,6), (2,7).

The case (2,6) is [Theorem 3.116af](91-three-six.md).
For the other five cases use the same pair and column equations
as in §1 there. By [Theorem 3.116ad](88-converging.md), every
event other than x has both side degrees between two and six.
Apply the upper bound to each row in every pair class, and both
bounds to column profiles. For each of A,B require at most three
columns of C-degree two and at least 28 edges to C, by
[Theorem 3.93aj](72-disjoint-four.md) and Theorem 3.22e.

## 2. Columns of C-degree six

Use the marked-column test of [§2 of Theorem 3.116af](91-three-six.md).
For α of type H,J,D, let k=6−1_{α in H} and a=|N_S(α)|.
The four group sizes are a, n−a, k−a, 9−n−k+a, dropping zeros.
Use W for **all** columns on the opposite side among A,B with
C-neighbourhood disjoint from that of α. Thus we count b for J.
We have 2 ≤ |W| ≤ 3, since all its members may be joined to α.
Every missed row other than x must meet W, as adding its edge
to α would violate the cap six. Count b as already covering S
when α belongs to J.

For α in D and h=7, W must also meet H. Otherwise x and α have
no common A-neighbour, and adding xα gives a (7,2) event with a
B-neighbour b seeing three in A, contrary to
[Theorem 3.93ab](53-nested-seven.md).

The table lists the excluded values of a. A dash means no test.

| (n,h) | D | J | H | H when W has size three |
|---|---|---|---|---|
| (1,4) or (1,5) | 0,1 | 0 | 0,1 | — |
| (1,6) | 0,1 | — | 0 | — |
| (1,7) | 0,1 | — | — | — |
| (2,7) | 0,1,2 | 0 | 0 | 1,2 |

In the last row this bounds the B-degree of a surviving α by two,
since its B-neighbours lie in W. The lower bound two is already
true on the actual support by Theorem 3.116ad.

## 3. Marking one row

Mark a member of S or R, keeping it in a group of size one.
For each column type its number of contacts is the sum of column
profile counts times the entry at this group. The tests below
exclude each indicated inequality separately. A,B,H stand for
the numbers of contacts of the marked row in those sets.

| Row | Cases | Excluded |
|---|---|---|
| S | n=1 | A ≤ 2, A ≥ 5, B ≥ 6 |
| S | (2,7) | A ≥ 6, B ≥ 6 |
| R | all five | A ≤ 2, A ≥ 6, B ≥ 6 |
| R | h=7 | H = 0 |
| R | h=5 | B ≥ 5 |

## 4. The last possible row of degree two

For (2,7) label the two members of S as y,z. Suppose y sees
two members of A. Both are in H. By [Proposition 3.92(d,e)](13-pair-reduction.md)
the A-lists of y,z are incomparable. Their intersection therefore
has size zero or one.

Use groups {y},{z},R. Remove the column classes of §2 excluded
unconditionally in this case. Impose the degree bounds from §3
on each endpoint of every row pair, including the requirement
that every R-row meets H. Fix the A-degree of y to two, both by
the profile count and within every pair class containing y.

The intersection count is the sum over H-profiles of their
multiplicities times the product of the first two profile entries.
Set it to zero or one, and use the corresponding H-flag on the
pair y,z. The zero case is excluded directly. For one, fix the
A-degree of z as above to each of 2,3,4,5. All four tests give
strict contradictions.

Finally undo the two completions in §1. The nonleaf A-degrees
have not changed, the B-degrees can only decrease and their
lower bound three holds already by [Theorem 3.93w](45-leaf-edge.md).
The C-degrees of B can only decrease. If b already saw three
in C, no new C-contact at b was possible, and a column of A
already seeing six cannot gain an edge either. This proves
all assertions. ∎

## Verification

    python -S search/degree30/verify_leaf_caps.py

The [checker](../search/degree30/verify_leaf_caps.py) uses
[59 integer certificates](../search/degree30/leaf_caps.json.gz)
and the error bounds of [§6 of the reverse-degree proof](51-reverse-limit.md).
