# A singleton has at most three reverse contacts

**Theorem 3.116ab (integer certificates).** In a (10,10,10)
realization let x in C see only b in B. Then b has **two or
three** neighbours in C. This holds over ℝ or ℂ in all dimensions
and in every triangle-free extension preserving the singleton.

The lower bound follows from [Proposition 3.116a](20-single-neighbour.md).
By [Theorem 3.116f](51-reverse-limit.md) it suffices to exclude
four reverse contacts. Suppose there are four, and write

    S = N_C(b) ∖ {x},     R = C ∖ ({x} ∪ S),
    J = N_A(b),           H = A ∖ J,             D = B ∖ {b}.

These sets have sizes 3, 6, 3, 7 and 9 respectively by
[Theorem 3.116l](63-four-balanced.md). Join x to all of H.
The key is to find a pair of rows in S with a unique common
neighbour in H and none in D. Splitting R by adjacency to
this common neighbour then gives just two cases.

## 1. The column profiles

Write (a,r) for the numbers of neighbours in S,R and put
k=a+r as in [Theorem 3.116x](80-four-cap.md). Use the same
split groups and joint projection as in §§1–2 of that proof.
Each test assumes one column α of the specified profile, so
the common-neighbour flag is required for pairs within its
neighbourhood. Keep the column restrictions of Theorem 3.116x.
The first five exclusions are independent.

| Test | Type | k | a |
|---|---|---:|---:|
| 1 | D | 3 | 3 |
| 2 | H | 3 | 3 |
| 3 | H | 3 | 0 |
| 4 | H | 2 | 1 |
| 5 | H | 4 | 1 |

Let W be the columns of the opposite context among A,B with
C-neighbourhoods disjoint from that of α. As before W contains
all opposite neighbours of α, and every member can be joined
to α simultaneously. Impose coverage by W of each missed group
of S or R whenever adding a row of that group to α would violate
a column restriction of Theorem 3.116x. For test 1 also require
W to meet H. Otherwise α could be joined to x, giving x degrees
(7,2) with b seeing three members of A, contrary to
[Theorem 3.93ab](53-nested-seven.md).

This leaves the following allowed table entries.

| Type | (a,r) |
|---|---|
| H | (0,2), (1,2), (2,1), (2,2) |
| D | (0,3), (1,2), (1,3), (2,1), (2,2) |
| J | (0,3), (0,4) |

In particular no H- or D-column sees all three rows of S.

## 2. A pair with no common D-neighbour

Use the model of [Theorem 3.116t](75-four-columns.md) with
the above table and the row bounds from Theorem 3.116x.
Thus in every pair class each endpoint has at most four
neighbours on each side and two S-rows always have the H-flag.
Keep the total of 9–11 contacts into J.

* **Tests 6–7.** With groups S,R exclude three columns in D
  missing S and two columns in H missing S, separately.
* **Tests 8–9.** Separate any pair of S as a group of size two,
  leaving groups of sizes one and six. Exclude two columns of
  H seeing both rows, then two columns of D seeing both rows.

By Theorem 3.116x every pair in S now shares exactly one H-column.
Hence exactly three H-columns see two rows of S. Use both facts
below, imposing the common count one throughout each pair class
within S.

* **Tests 10–11.** Mark u in S as a group of size one. Suppose
  u sees just two members of D. Fix that count in every pair
  class involving u. Exclude H-degree at least four and H-degree
  at most three separately.
* **Test 12.** All rows in S now see exactly three members of D,
  since their B-degrees are three or four and include b. Fix
  these counts in every pair class. Mark u in S and exclude
  H-degree at least four. Thus all three S-rows see exactly
  three members of H as well.

Let d_i be the number of D-columns seeing i members of S. Then

    d₀+d₁+d₂ = 9,     d₁+2d₂ = 3·3 = 9.

Consequently d₂=d₀≤2. At most two of the three unordered pairs
in S can share a D-column. Take a pair u,v which does not.

## 3. Closing the two cases in order

Let α in H be the unique common neighbour of u,v there.
It meets r=1 or 2 rows of R. Use the groups

    {u,v},   S ∖ {u,v},   R ∩ N_C(α),   R ∖ N_C(α),

of sizes 2,1,r,6−r. No D-column meets both rows of the first
group. Require an H-column of profile (2,0,r,0), together with
its implied common H-flags. Use the joint projection of
[Theorem 3.116x, §2](80-four-cap.md). Here W is exactly the
set of D-columns missing the first and third groups, since b
shares x with α. As α sees 3+r rows including x,

    2 ≤ |W| ≤ 6−r.

The sole member of the second group must meet W, since
otherwise joining it to α would give a column meeting all
of S. The last group must also be covered by W.

* **Test 13, r=2.** An uncovered row of the last group could be
  joined to α, contradicting k≤4. This test excludes r=2 even
  without using the exact row degrees from tests 10–12.
* **Test 14, r=1.** If a row of the last group could be joined
  to α, the same pair u,v would still share no D-neighbour.
  It would have the same common H-column α, now meeting two
  rows of R. Test 13 excludes this in the enlarged graph too.
  Thus the coverage inequality for the last group holds here.
  Impose also the exact H- and D-degrees of three throughout S.

In each case coverage is used only through the lower bound on
the number of W-contacts into each missed group by its size.
Both cases give contradictions, proving the theorem. ∎

## Verification

    python -S search/degree30/verify_four_shape.py

The [checker](../search/degree30/verify_four_shape.py) uses
[fourteen integer certificates](../search/degree30/four_shape.json.gz)
and the error bounds of [§6 of the reverse-degree proof](51-reverse-limit.md).
All upper bounds are strictly negative. The extra conditions
require no new kinds of variables.
