# Column and row bounds when a singleton faces degrees (3,4)

**Theorem 3.116af (integer certificates).** In a (10,10,10)
realization let x in C see only b in B, and b see three members
of C and four of A. Put

    S = N_C(b) ∖ {x},      R = C ∖ ({x} ∪ S),
    J = N_A(b),            H = A ∖ J,             D = B ∖ {b}.

Thus S,R have sizes 2,7 and H,J,D have sizes 6,4,9. Then

* Every row of S sees three or four in H, none in J and three
  to five in B. For the two H-neighbourhoods the only possible
  sorted sizes and intersection size are
  **(3,3;0), (3,3;1), (3,4;1), (3,4;2), (4,4;2)**.
* Every row of R sees three to five in A and three or four in B,
  meeting both H and J.
* Each column of H sees **two to four** in S ∪ R. Each column
  of J or D sees **two to five** there. Any column of D seeing
  five meets both rows of S. In particular every column of A or
  B has full C-degree at most five.

This holds over ℝ or ℂ in all dimensions, for any triangle-free
extension with the prescribed contacts. For fixed lists at b,
the conclusions on contacts between S ∪ R and H,J,D hold even
for actual edges, by deleting all added edges except those at b.

## 1. Row groups

Complete x to H. Each member of S sees a proper subset of H by
[Proposition 3.14](04-support-structure.md), and every member
of R meets J, since otherwise one could add its edge to b in
violation of [Theorem 3.116ab](86-four-shape.md). Use the same
two-group model as in [Theorem 3.116ae](89-three-five.md), now
with the above sizes. In particular this retains the general
lower bounds two in A and three in B for S ∪ R and both extra
projection tests of [Theorem 3.116l](63-four-balanced.md).

Write k for a column's number of neighbours in S ∪ R, and a for
its number in S. The full C-degree is k+1 for H and k for J,D.
By the corollary of [Theorem 3.116ad](88-converging.md), every
column has side degrees from two to six. Thus k is initially
in 1..5 for H and 2..6 for J,D. The checker retains redundant
k=6 classes on H in tests 1–9, bounding their scaled mass by
9/25 times their count, valid since both quantities vanish.

**Tests 1–3.** Mark one row of S, using group sizes (1,1,7).
Its contact count in a column type is the sum of profile counts
times the entry for that row. Exclude, separately, at most two
in A, at least five in D, and at least five in A. Henceforth
apply the resulting bounds in every pair class involving a
member of S, multiplying by the class count.

## 2. A marked column

For a column α in H,J,D, split S,R according to its contacts.
The group sizes and profile are

    sizes      (a, 2−a, k−a, 7−k+a),
    profile    (a,   0, k−a,     0).

Omit empty groups. Require at least one such column and impose
the corresponding common-neighbour flags. Use the joint projection
of [Theorem 3.116x, §2](80-four-cap.md) onto α and all columns
of the opposite side among A,B sharing a C-neighbour with α.
The profile fixes the whole C-neighbourhood and so is unique by
Proposition 3.14.

Let W be the columns on the opposite side with C-neighbourhood
disjoint from that of α, **excluding b**. When α is in A, b is
compatible exactly for α in J, in which case they are adjacent.
One can join α to all of W simultaneously. By the side lower
bound two and [Theorem 3.93m](34-strict-total.md),

    2 − 1_{α in J} ≤ |W| ≤ 9 − k − 1_{α in H or J}.

The first nine tests use only the weaker lower bound one.
Whenever an increment from k to k+1 has been excluded, each
missed row in S ∪ R must meet W, except that b already serves
for rows of S when α is in J. Otherwise we could add that row's
edge to α while preserving the hypotheses. Thus the sum of
contact counts from W into each such missed group is at least
the group size.

**Tests 4–9.** Exclude in order

    (J,6,0), (H,1,0), (H,1,1), (D,6,0), (D,6,1), (D,6,2)

in (type,k,a) notation. Apply the coverage bound just for k=6,
where an increment would violate the side cap six. This leaves
k in 2..5 throughout H,J,D.

## 3. Tighter bounds

**Tests 10–11.** With these smaller ranges, in the unsplit model
exclude at least three H-columns seeing both members of S and
at least two H-columns seeing neither. The two H-neighbourhoods
therefore have intersection size at most two and union size at
least five. Together with the six available columns this gives
the stated list.

**Tests 12–16.** Mark a member of R using sizes (2,1,6). Exclude
respectively at most two in A, at least five in B, zero in H,
at least six in A and at least six in B. The last bound is
redundant. Apply these inequalities in each relevant pair class
in the following tests, retaining also the bounds of tests 10–11.

**Tests 17–21.** Use §2 again, excluding

    (H,5,0), (H,5,1), (H,5,2), (D,5,0), (D,5,1).

Here an increment would give full C-degree seven for H and the
excluded k=6 for D. Thus the coverage bound applies in all five
tests. ∎

## Verification

    python -S search/degree30/verify_three_six.py

The [checker](../search/degree30/verify_three_six.py) uses
[21 integer certificates](../search/degree30/three_six.json.gz)
and the error bounds of §6 of the
[reverse-degree proof](51-reverse-limit.md). Projections precede
taking real parts throughout.
