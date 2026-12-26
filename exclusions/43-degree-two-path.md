# At most two edges per component

**Theorem 3.93u (integer certificates).** In a positive ten-event
context C the degree-two neighbourhoods in B cannot include the
three pairs {1,2}, {2,3}, {3,4}. This holds in a triangle-free
extension as well, over ℝ or ℂ in every dimension, with no size
assumption on the other contexts.

Together with [the forest theorem](37-forest.md) and
[the star exclusion](42-degree-two-star.md), the degree-two
neighbourhoods between two ten-event contexts form a disjoint
union of **isolated edges and two-edge paths**. Five such rows
require either one two-edge path and three isolated edges or two
two-edge paths and an isolated edge.

Opposite a (6,3) event in (10,10,10), only the following cases from
[the antichain classification](41-comparable-triples.md) remain,
up to relabelling the four available columns and three rows.

    {1,2}, {1,3},   {2,3,4}
    {1,2}, {1,3,4}, {2,3,4}
    {1,2,3}, {1,2,4}, {1,3,4}

In particular at least one of the three rows must see **three**
columns in the actual support.

## 1. Test used throughout

Assume the three displayed pairs in the theorem occur. Call the
other seven rows external. Encode their contacts with columns
1,2,3,4 by summing 2^(j−1) over the columns j they see. We use
the same matrix tests as for the star. Always use the three
original row equations. Never use row equations for external
rows, which may have other neighbours. A **closed** column is
one for which all neighbours have been listed, so its sum
equation is valid.

Each excluded list below has an integer certificate, on the
m displayed rows and the four columns, using only the indicated
equations. Use the Gram matrix and target D≤0 of
[the forest proof](37-forest.md). Two external rows may share
an unlisted neighbour, so their B-projections have unrestricted
inner product. Otherwise the equations apply unchanged. Each
certificate gives a positive definite matrix M with tr(MG) equal
to a positive multiple of D modulo the equations. This contradicts
the nonzero positive semidefinite Gram matrix G.

## 2. Restricting the two middle columns

First consider external rows meeting column 2.

* Codes 7,14,15 are directly excluded. This leaves 2,3,6,10,11.
  No two of these codes, allowing repeats, can occur together
  if one of them is 3,6 or 11.
* A row of code 3 or 11 would therefore close column 2, and
  each is excluded with this column equation. Code 6 would
  close both 2 and 3, by also applying the pair tests with the
  path reversed. It is excluded with both equations.
* Among codes 2 and 10 no three can occur, with repetitions
  allowed.

This takes 3+12+3+4 tests. Reversing the path, the only external
codes meeting column 3 are 4 and 5, again at most twice in total.
Hence the two middle columns have disjoint external neighbourhoods.
List all external rows meeting them and close both columns for
the rest of the proof.

If one has two such rows, label it column 2. The two codes from
{2,10} form one of three multisets. Together with zero or one
code from {4,5} there are nine cases. With two more codes from
{4,5} there are six cases up to path reversal. These 15 tests
exclude all possibilities with two external contacts on one side.

## 3. Finishing with the end columns

With at most one external neighbour of each middle column, the
lists up to reversal are

    [], [4], [5], [2,4], [2,5], [10,5].

All unlisted external rows have codes in {0,1,8,9}.

* For [], [4], [2,4] and [2,5], exclude adding a row of code 1
  or 9. Then column 1 is closed and its equation rules out each
  list.
* For [5], an additional row of code 9 or two of code 8 are
  excluded. With zero or one of code 8, column 4 is closed and
  its equation excludes both cases.
* For [10,5], an additional row of code 9 is excluded. The list
  with column 1 closed is impossible, as is closure of column 4
  by reversal. Thus both codes 1 and 8 must occur in addition.
  This last list is excluded too.

These are the last 19 tests. ∎

The [integer data](../search/degree30/degree_two_path.json) contain
56 matrices of orders 22 to 34. Run the
[checker](../search/degree30/verify_degree_two_path.py) from the
repository root to verify the coefficient identities and positive
leading principal minors.

    python -S search/degree30/verify_degree_two_path.py

## 4. A six-cycle with three distinct witnesses

There is a common feature of the three remaining patterns.
Let D be the three neighbours of x and U the four unused columns
opposite a (6,3) event x, even if specified in an extension.
By triangle freedom each row of D has all its actual contacts
in U. Apply the classification above to the **actual** edges.
Then three columns of U induce with D a six-cycle in the actual
support, and **each of the three missing pairs has a distinct
actual common neighbour in the context of x**.

Indeed a missing pair without a common neighbour can be added
while preserving triangle freedom. In the first pattern take
columns 1,2,3. Filling any of the three cycle holes produces
a containment or a full row, forbidden by Theorem 3.93s.
In the last pattern use columns 2,3,4 and again any addition at
a hole produces a full row. In the middle pattern the last two
rows each lack just one column, so their holes are witnessed.
At least one of the first row's two missing contacts must be
witnessed as well. Otherwise both could be added, since neither
addition changes any edges to the context of x. Take columns
1,2 and the witnessed column. Finally, a common witness for two
holes of the cycle would form a triangle with a cross edge.
None of the witnesses can be x, which misses all of U. ∎

## 5. A signed lower bound at every hole

The three columns in §4 can be chosen so that **each** missing
pair i,j of the six-cycle satisfies

    c_ij := [Π_A f_i, Π_A f_j] > 1/4000,

where A is the context of x and [v,w]=9 Re ⟨v,w⟩. In the middle
pattern one can replace 1/4000 by 1/125 and in the last by 3/125.
In particular at least one actual witness gives a strictly positive
real contribution to c_ij at each hole.

To see this, formally fill one or two holes in the three rows to
produce one of the forbidden patterns from
[the antichain proof](41-comparable-triples.md). Use the actual
vectors throughout. We do not assume triangle freedom at the
filled positions. Their overlaps remain zero, so the sum equations
still hold. A disjointness equation retained for B-projections
remains valid since contacts were only enlarged. The only required
correction is that each filled pair may now have c_ij≠0. The
entries for (P_i,P_j), (f_i,P_j), (P_i,f_j), with P_i=Π_A f_i,
all equal c_ij. Thus the corresponding certificate gives

    tr(MG) = L D + ∑ q_ij c_ij,
    q_ij = 2(M_{P_i,P_j}+M_{f_i,P_j}+M_{P_i,f_j}),

summing only over the filled positions. The quantity D≤0 still
uses the original projections on the actual rows. If the
antichain proof calls for an extra row, use its actual contacts.
In each case one of the certificates applies. In particular for
the codes (3,7,14), use any forbidden external contact if present,
otherwise the test for two rows of code 9 if present, and failing
both use the column equation with zero or one extra row.

Write M₀ for M with the state row and column removed. Completing
the square at the state coordinate gives

    ∑ q_ij c_ij ≥ tr(MG) ≥ 9 det(M)/det(M₀).

All 34 matrices have strictly positive q_ij at each nominal edge
in the first three rows, and the last bound exceeds each such
q_ij divided by 4000.

* In the first pattern fill any one of the three indicated cycle
  holes. After relabelling this gives (3,5,15) or (3,7,14).
* In the last pattern filling any one hole gives (7,11,15).
  The full row's filled entry is at a column common to the other
  two. On these two columns its coefficients q agree and
  9 det(M)/det(M₀) > 3q/125.
* In the middle pattern filling the hole of either three-set
  gives (3,14,15), where the bound exceeds q_ij/125. Fill both
  holes of the two-set together to give (7,11,15). The two
  c_ij then sum to more than 3/125 by the preceding calculation,
  so choose the larger for the cycle.

These comparisons are verified with the already stored matrices
by [the checker](../search/degree30/verify_signed.py).

    python -S search/degree30/verify_signed.py

## 6. Every remaining row needs a witness too

For each of the seven C-rows w outside D there is a column j in U
with c_wj > 1/800 in the notation of §5. In particular w and j
have a common actual A-neighbour. In the last pattern, **each**
of the three displayed triples of columns contains such a j.

For the first assertion use the Gram matrix and sum equations
of [the comparable cases](41-comparable-triples.md) with one
extra row w. Formally give w all four contacts in U. Use the
original three row equations, no equation for w and no column
equation. With this choice the lists of codes are

    (3,5,14,15), (3,13,14,15), (7,11,13,15).

Apply the correction in §5 to the last row, including its true
contacts, whose c_wj vanish. The [four extra matrices](../search/degree30/cycle_cover.json)
give q_wj>0 and

    ∑ q_wj c_wj ≥ 9 det(M)/det(M₀) > (∑ q_wj)/800.

For the last pattern consider any triple of columns seen by a row
of D. Relabel to make it {1,2,3}. If w already sees column 4 its
contribution at 4 vanishes, proving the result on the triple.
Otherwise use (7,11,13,7), formally giving w just the first
three contacts among U. The same strict inequality holds with
both sums over those three columns. Thus the bound holds on
each such triple.

    python -S search/degree30/verify_cycle_cover.py
