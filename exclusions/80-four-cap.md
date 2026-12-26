# Reverse degree four forces a pair with all but one side degree three or four

**Theorem 3.116x (integer certificates).** In a (10,10,10)
realization let x in C see only b in B, and b see four rows of C.
Use the notation of [Theorem 3.116t](75-four-columns.md). Then

* Every column of B sees three or four rows of C. In particular
  the pair has at least **31 edges**.
* Every row of C except x sees three or four columns on each side.
  Every pair in S shares a neighbour in H.
* Every column of A sees between two and four rows of C other
  than x. Each H-column seeing exactly two such rows meets R.
  The three J-columns have sorted C-degrees 333, 334 or 344.
* A column in H or D seeing four rows of C other than x meets
  either one or two of the three rows in S.

These statements apply in every dimension over ℝ or ℂ in any
triangle-free extension satisfying the hypotheses. The bounds for
A and D also hold for actual contacts, by keeping only the actual
support and the four prescribed contacts at b towards C.

## 1. Splitting both groups

Complete x to H. Write k for the number of neighbours of a
column α in S ∪ R, and a for the number in S. Split S,R by
adjacency to α as in [Theorem 3.116u](77-four-unique.md).
The sizes and the profile of α are

    sizes     (a, 3−a, k−a, 6−k+a),
    profile   (a,   0, k−a,     0).

Omit empty groups. Require at least one such column, imposing
its common-neighbour flag on every pair from the indicated
neighbouring groups, including pairs in the same group. The
first ten tests use the same bounds as in §1 of Theorem 3.116u.

| Tests | Type | k | Values of a excluded |
|---|---|---:|---|
| 1–4 | H | 5 | 0, 1, 2, 3 |
| 5–7 | D | 5 | 0, 1, 2 |
| 8 | H | 2 | 2 |
| 9–10 | D | 2 | 1, 2 |

## 2. A joint projection

Apply the count bounds of Theorem 3.116t for the number of twos
in J and D and for the total number of J-contacts. In test 11
discard k=5 in H. In tests 12–17 discard k=5 in both H and D.

| Tests | Type | k | Values of a excluded |
|---|---|---:|---|
| 11 | D | 5 | 3 |
| 12 | D | 2 | 0 |
| 13 | J | 2 | 0 |
| 14–15 | H | 4 | 0, 3 |
| 16–17 | D | 4 | 0, 3 |

The split groups fix the entire C-neighbourhood of α. Write O
for the opposite context among A,B. Let W be the columns in O
whose C-neighbourhoods are disjoint from that of α. Membership
in W is determined by the column profile. All O-neighbours of
α lie in W, and conversely one may join α to every member
of W while preserving triangle freedom. By
[Theorem 3.116u](77-four-unique.md) and the total degree
bound of [Theorem 3.93m](34-strict-total.md),

    2 ≤ |W| ≤ 9−|N_C(α)|.

The checker counts W excluding b, which belongs to W exactly
when α is in J. Theorem 3.116u also forbids members of W of
full C-degree at least 10−|N_C(α)|.

For tests 11, 14 and 15 every row of C missing α must meet W.
Otherwise that row could be joined to α. If the row is different
from x this would contradict k≤5 in D or k≤4 in H respectively.
If the row is x, only test 11 is relevant. This would give x
degrees (7,2) with one of its B-neighbours b seeing three members
of A, contradicting [Theorem 3.93ab](53-nested-seven.md).
Thus in these tests the members of W have at least as many
contacts into each missed group as the group's size. In test 11
W also meets H.

Finally the projections onto α and all columns in O ∖ W have
mutually orthogonal ranges. Indeed every such column shares a
C-neighbour with α. In the notation of
[§§4–5 of the reverse-degree proof](51-reverse-limit.md), take
the list L consisting of

* the group sums X_i and the vector of x,
* Π_A X_i and Π_B X_i for the groups other than x.

The tests use the positive semidefinite matrix

    Gram(L) − ∑_{z in {α} ∪ (O ∖ W)} Gram(P_z L).

All entries are available. For z on the same side as the projector
the projected group term is P_z X_i. On the other side it is
the Q_i of the column table. The profile of α occurs only once by
[Proposition 3.14](04-support-structure.md). As usual projections
precede taking real parts.

## 3. Marking one row or a pair

Use the column bounds 2≤k≤4 throughout, with k≥3 in D.
Retain the count bounds on J from Theorem 3.116t and exclude
k=a=2 in H. With these restrictions use the marked-row test
of [Theorem 3.116q](69-four-rows.md). Fixing a contact count
at one row imposes it in every pair class involving that row,
after multiplying the count by the class size.

* **Test 18.** Mark u in S and suppose u sees at least four
  columns of D, hence at least five in B. It sees exactly three
  in H by the total bound eight and the lower bound three.
* **Test 19.** Mark u in R and suppose u sees at least five
  columns in A. It sees exactly three in D and exactly two in J,
  using the same bounds and at most three in H.
* **Test 20.** Split S into a specified pair and the remaining
  row. Require at least two ordered pairs within the first group
  with H-flag zero, as would hold if they had no common neighbour
  in H.

All three tests give contradictions. The edge count is at least
4+9·3, and the J triples follow from Theorem 3.116t. ∎

## Verification

    python -S search/degree30/verify_four_cap.py

The [checker](../search/degree30/verify_four_cap.py) uses the
[twenty integer certificates](../search/degree30/four_cap.json.gz)
and the error bounds of §6 of the reverse-degree proof.
The extra projection uses no new variables.
