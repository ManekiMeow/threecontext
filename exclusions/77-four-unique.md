# Reverse degree four forces a unique singleton

**Theorem 3.116u (integer certificates).** In a (10,10,10)
realization let x in C see only b in B, and b see four rows of C.
Then **x toward B is the only side degree one** in the entire
graph. Also every pair of columns in A and B with disjoint
C-neighbourhoods has at most nine C-neighbours in total.

Both conclusions hold over ℝ or ℂ in all dimensions, including
in any triangle-free extension satisfying the hypotheses.
Uniqueness holds even on the actual support if some of the four
reverse contacts are added edges.

## 1. Complementary columns

Keep S,R,H,J,D as in [Theorem 3.116t](75-four-columns.md).
A column in J sees at most four rows of C and any column of B
at most five. A column in H sees at most six, of which at most
five lie outside x. Thus two disjoint C-neighbourhoods with union
C must belong to H,D. Indeed b sees x and only three other rows.

Complete x to H. A complementary pair in H,D remains complementary
since the member of D misses x. Denote the full C-degree of the
member of H by k, so k=5 or 6. Let a of its neighbours be in S
and put l=k−1−a. Split S and R into neighbours and non-neighbours
of that column. The group sizes and two column profiles are

    sizes      (a, 3−a, l, 6−l),
    H profile  (a,   0, l,   0),
    D profile  (0, 3−a, 0, 6−l).

Omit empty groups. Use the same tests as in §2 of Theorem 3.116t,
keeping all its individual column degree caps and row bounds.
For each profile require the corresponding type flag whenever
both rows of a pair belong to the indicated neighbouring groups.
The sum of the two profile counts must be at least two.
The first eight certificates contradict this for k=6,5 and
a=0,1,2,3.

## 2. A second singleton between A and B

Retain the actual support and the four specified contacts at b
towards C, deleting all other added edges. By Theorems
[3.116q](69-four-rows.md) and [3.116t](75-four-columns.md)
the nine nonleaf rows of C have at least three actual neighbours
on each side and every A- or B-column has at least two actual
C-neighbours. Suppose a column y of A or B sees just one column
z of the opposite context. Complete x to H, then join y to every
row of C missing z. The resulting graph is triangle-free because
y still sees just z in the opposite context.

If this adds a new B-neighbour at x, then x has degrees (7,2)
and y remains a singleton, contrary to
[Theorem 3.93ak](74-seven-singleton.md). Otherwise the hypotheses
of §1 still hold, as b cannot be y since b sees three columns
of A. But y,z now have complementary C-neighbourhoods.

## 3. Two singletons at x

Suppose x has only one actual A-neighbour h. Necessarily h is
in H and it misses all of S. Indeed for any u in S the
length-three path between x and u in
[Proposition 3.14](04-support-structure.md) must exist on the
actual support. It cannot start through b, since u misses J
even after the specified b-contacts have been added. Thus it
starts through h, and its last two edges preclude h being
adjacent to u by triangle freedom.

Write r for the number of neighbours of h in R. Then r≥2 by
Theorem 3.116t, and r≤3 by [Theorem 3.116f](51-reverse-limit.md)
applied to the singleton x toward A **before** completing x to H.

After completion use groups S, the r neighbours in R, and the
6−r others. Require an H-column of profile (0,r,0), including
the common H-flag inside the second group. Every other profile
in H has zero projected energy of x, since P_α f_x vanishes
for every α in H except h. This sets the x,x entry in each
of those column Gram matrices to zero. Test 9 for r=3 uses
profile count at least one. Test 10 for r=2 uses count exactly
one, since that profile specifies the whole C-neighbourhood
and two identical neighbourhoods contradict Proposition 3.14.
Both yield contradictions. This completes the proof. ∎

## Verification

    python -S search/degree30/verify_four_unique.py

The [checker](../search/degree30/verify_four_unique.py) uses
[ten integer certificates](../search/degree30/four_unique.json.gz)
and the bounds in [§6 of the reverse-degree proof](51-reverse-limit.md).
Every upper bound is strictly negative. No new types of variables
are used.
