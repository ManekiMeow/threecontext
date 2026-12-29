# Four reverse neighbours restrict all columns into C

**Theorem 3.116t (integer certificates).** In a (10,10,10)
realization let x in C see only b in B, and b see four rows of C.
Keep the notation of [Theorem 3.116q](69-four-rows.md).

    S = N_C(b) ∖ {x},     R = C ∖ ({x} ∪ S),
    J = N_A(b),           H = A ∖ J,             D = B ∖ {b}.

Write k for the number of neighbours in C **other than x**.
Then the following bounds hold.

| Type | Size | k | Number with k=2 |
|---|---:|---:|---:|
| H | 7 | 2–5 | unrestricted here |
| J | 3 | 2–4 | ≤1 |
| D | 9 | 2–5 | ≤1 |

The sorted triples of k in J are among 233, 234, 244, 333, 334, 344.
Every row of R has at most four B-neighbours, at most three in H
and total degree at most eight. Thus **each of the nine rows other
than x has total degree at most eight**.

These statements apply in every dimension over ℝ or ℂ in the
actual support or in any triangle-free extension satisfying the
hypotheses. In particular every column of A or B has at least two
actual C-neighbours, and **only x can have a side degree seven**
in such an extension.

## 1. Column counts and row degrees

By [Theorem 3.116l](63-four-balanced.md), J consists of three
actual neighbours of b. Join x to all of H. This affects none of
the quantities k. Use the model in §1 of Theorem 3.116q, including
the side degree cap seven from [Theorem 3.116p](67-no-eight.md).
Use that theorem's marked-row construction with no row marked
unless specified below. In each pair class apply the bounds of
Theorem 3.116q to both endpoints, omitting some upper bounds
for R as indicated below. If a pair involves R, its three flags
cannot all vanish by the common-neighbour conclusion there.

For each type T and group count vector d, the column table includes
the number of columns of that type with those counts. The sum of
the components of d is k. Each test adds the stated violation as
a nonnegative form. For example, existence of a column of a
particular type and degree adds the corresponding count minus one.

* **Tests 1–5.** With groups S,R of sizes 3,6, omit the upper
  bounds on the two side degrees of R from Theorem 3.116q.
  Exclude the following (T,k) in order, deleting each class
  from the table after its exclusion.

      (J,1), (D,1), (H,1), (D,7), (J,6).

  For H the case k=0 is already impossible by
  [Proposition 3.116b](20-single-neighbour.md), and for J no
  column meets S. Thus 2≤k≤6 throughout.
* **Tests 6–8.** Mark u in R, giving groups of sizes 3,1,5.
  First exclude B-degree at least five at u. Then use both
  side bounds of five on R from Theorem 3.116q. Exclude total
  degree at least nine at u, then A-degree at least five if
  u meets J just once. In the last test the number of contacts
  of u in J summed over each pair class involving u equals
  that class's size. If u meets J twice its H-degree is at most
  three already. This proves the claimed row bounds.
* **Tests 9–13.** Return to S,R and use the B-degree bound five
  on R. For each of J,D exclude at least two columns with k=2.
  Exclude a sum of the three J-degrees k at most seven or at
  least twelve. Finally exclude a column of H with k=6 meeting
  fewer than three rows of S.

## 2. Splitting R by a column

For the remaining tests use the side degree bounds of five on R
and the new bounds from tests 6–8. For tests 14–16 exclude a
column of D with k=6 meeting exactly 0, 1 or 2 rows of S,
respectively. This leaves only the case of three contacts in S
and three in R, for both H and D.

For tests 17–18 split R into the three neighbours of the
hypothesized column and the three remaining rows. Apply the same
model with group sizes 3,3,3. Require at least one column of
the specified type H or D with d=(3,3,0). Whenever both rows
of a pair belong to the first two groups their flag for this
type must be one, since they share that column. The two
contradictions give k≤5 for H,D.

Finally suppose a column j of J sees five rows of R. Split R
into those five and the remaining row v. Require a J-column
of profile (0,5,0) and the J-flag for every pair among the five.
Let W consist of the D-columns with no neighbour among the five.
One may join **all** of W to j while keeping triangle freedom.
As j already sees b and five rows, |W|≤3 by
[Theorem 3.93m](34-strict-total.md). Also some member of W
must see v. Otherwise one could join v to j, since v misses b
and every D-neighbour of j belongs to W. This contradicts
test 5, which applies in the enlarged graph as well. Test 19
uses these two inequalities and excludes j.

The table follows. The J triples use the sum bounds 8–11 and
the restriction to at most one two. In particular between two
and five of the six rows in R meet J twice, as every row in R
meets it once or twice.

## 3. Consequences for extensions

To obtain the lower bounds on actual C-neighbours, keep only the
actual support and the four prescribed contacts at b towards C,
then run the proof. Joining x to H affects no k. In the original
extension every member of A or B therefore sees between two and
six rows of C. If it had side degree seven toward the remaining
context, the total degree bound nine would force a (7,2) event,
impossible with a singleton by [Theorem 3.93ak](74-seven-singleton.md).
The nine other rows in C have side degrees at most five by
Theorem 3.116q, proving the last assertion. ∎

## Verification

    python -S search/degree30/verify_four_columns.py

The [checker](../search/degree30/verify_four_columns.py) uses
[integer certificates](../search/degree30/four_columns.json.gz)
and the error bounds of [§6 of the reverse-degree proof](51-reverse-limit.md).
The subdivisions and inequalities add no new kinds of variables.
All nineteen upper bounds are strictly negative.
