# Four reverse neighbours force a common neighbour for every nonleaf pair

**Theorem 3.116q (integer certificates).** In a (10,10,10)
realization let x in C see only b in B, and b see four rows of C.
Set

    S = N_C(b) ∖ {x},     R = C ∖ ({x} ∪ S),
    J = N_A(b),           H = A ∖ J,             D = B ∖ {b}.

Then the nine other rows of C have the following degrees.

| Rows | In A | In B | Total | In J |
|---|---:|---:|---:|---:|
| S | 3–4 | 3–5 | ≤8 | 0 |
| R | 3–5 | 3–5 | ≤9 | 1–2 |

**Every pair among these nine rows has an actual common neighbour**
in A or B. Joining x to all of H makes all 45 pairs of C share a
neighbour in the resulting graph.

The statement holds over ℝ or ℂ in all dimensions, including
in any triangle-free extension satisfying the hypotheses. The
table also holds for actual degrees with the same partition S,R.
In particular, the A side has no degree-two row among these nine,
even if some of the specified b-contacts to S are added edges.

## 1. Marking one row

By [Theorem 3.116l](63-four-balanced.md), J consists of three
actual neighbours of b and every row in R actually meets J.
Join x to H, preserving triangle freedom since x sees only b
in B. Every S row misses J and has a proper subset of H as its
A-neighbourhood by [Proposition 3.14](04-support-structure.md).
All nine rows have at least three B-neighbours by
[Theorem 3.93w](45-leaf-edge.md) and at least two A-neighbours
by [Proposition 3.83(d)](13-pair-reduction.md).

Use §§2–6 of the [reverse-degree proof](51-reverse-limit.md),
with the general degree conditions as in
[Proposition 3.116h](54-four-four.md). Discard any column with
more than seven C-neighbours by [Theorem 3.116p](67-no-eight.md).
Add the reflected Bessel inequalities and the simultaneous partner
test with Π_A−Π_B from [Theorem 3.116l](63-four-balanced.md).
Neither test needs the two-column assumption of that proof.

Choose a row u and subdivide S,R into three groups as follows.

| Choice | Ordered groups | Sizes | Groups adjacent to b |
|---|---|---|---|
| u in S | {u}, S ∖ {u}, R | 1, 2, 6 | first two |
| u in R | S, {u}, R ∖ {u} | 3, 1, 5 | first |

All groups in S miss J. The pair test for no common neighbour
requires the H,J,D flags all zero and at least one row in R,
since any two rows of S share b. A group of size one has no
internal pair. Its individual Gram entries are still supplied
by pairing it with the other groups.

For column type T in H,J,D let c_T denote the sum of column
counts weighted by the number of neighbours in the marked group.
That weight is zero or one and c_T is precisely the marked row's
degree into T. Write m=c_H+c_J, r=c_D. The following tests add
the violation as a nonnegative form. For example, the first test
adds 2−m.

| Marked group | Separately excluded hypotheses |
|---|---|
| S | m≤2, m≥5, r≥5, m+r≥8 |
| R | m≤2, c_H=0, c_J≥3 |
| R | m≥6, r≥6 |

In the last line use the first two lines' bounds on each member
of every pair, retaining only m≥3 for R there. The bounds hold
pointwise, hence after summing over any pair class. As S rows
also see b, the table follows. The total bound of nine uses
[Theorem 3.93m](34-strict-total.md).

## 2. Excluding far pairs

Call two rows far if they share no neighbour in A or B.
Among the nine rows there is at most one unordered far pair.
Indeed put t_y=9p_y and u_y=1−t_y, so the total deficit of
these nine rows is t_x≤9/25. A far pair costs at least 1/5 by
[Proposition 3.93(a)](13-pair-reduction.md), excluding two
disjoint such pairs. If y has two far partners z,w, put
a=u_y, c=u_z+u_w. The same proposition gives

    9a+c ≥ 2,      2a+9c ≥ 2.

Taking respectively seven and eight copies gives
79(a+c)≥30, again too much.

For R–R and S–R use the unsplit groups S,R of sizes 3,6, with
the marked-row bounds used for the last line of §1. A far pair
is exactly a pair with all three flags zero. Exclude at least
two ordered R–R pairs of that class, then at least one S–R pair
of that class with S first. For the latter test use one further
positive semidefinite matrix. In the notation of §4 of the
reverse-degree proof, let F be the seven fixed vectors, and let
G₀ be their Gram matrix summed over the far S–R pairs. Then

    Gram(F) − G₀ ⪰ 0.

Indeed the number of such pairs is zero or one, and the same
fixed vectors occur in every pair. The checker scales both
terms by the common integer factor of the aggregate Gram.

Now retain only the actual support, the stated contacts at b
and the edges from x to H. This is still a valid graph, so all
the preceding conclusions apply. No added edge at b or x can
supply a common neighbour to a pair involving R among the nine.
The bounds on the actual degrees also follow, since only a
B-contact of an S row can be added there and the lower bound of
three in B holds on the actual support.

Finally, two rows in S without an actual common neighbour would
have zero H,J,D flags and at least one of them, say y, would
have an added edge to b. Mark y as the singleton group in S.
Use the bounds of §1 including c_H≥1 and c_J≤2 on R rows.
The projection P_b f_y vanishes since y misses b on the actual
support. This sets one diagonal entry of the aggregate Gram
matrix to zero, at index 9 of the marked row's list with indices
starting at zero. Exclude at least one pair of the marked group
with the remaining S group having all three flags zero.
This proves the assertion about actual common neighbours.
Every one of the nine rows meets H, so completion at x gives
the claim about all 45 pairs.

## Verification

Run the [checker](../search/degree30/verify_four_rows.py) with
the [integer data](../search/degree30/four_rows.json.gz).

    python -S search/degree30/verify_four_rows.py

All twelve integer upper bounds from §6 of the reverse-degree
proof are strictly negative. The new tests introduce no additional
scalar variables. ∎
