# A singleton with two neighbours across

**Theorem 3.116m (integer certificates).** Suppose x in C sees
only b in B and b sees just two events a,c in A. In every
maximal triangle-free extension preserving these hypotheses,
b sees **exactly three events in C**. Each of a,c sees at most
six in C, and each has a C-neighbour the other misses.

More precisely, in the actual support put

    T = {y in C : y has no nonzero overlap with a or c}.

Then |T|=3. In the maximal extension T is exactly the set
of C-neighbours of b. For each y in T and each j in {a,c}
there is an **actual** common B-neighbour of y,j. The result
applies over ℝ or ℂ in any dimension in (10,10,10).

## Reduction to one or two rows besides x

Complete x to H=A∖{a,c}. This creates no triangle since b
is the only B-neighbour of x. We can now take a maximal
extension. By [Theorem 3.93m](34-strict-total.md) x already
has its maximum total degree. Thus x stays a singleton into
B, and b still sees just J={a,c} in A.

Write S=N_C(b)∖{x}, n=|S|, R=C∖({x}∪S), D=B∖{b}.
By [Proposition 3.116c](36-leaf.md),
[Theorem 3.116f](51-reverse-limit.md) and
[Theorem 3.116l](63-four-balanced.md), n=1 or 2.
Every row of R meets J by maximality, and those of S miss J.

The first two certificates show that neither member of J
can see seven or more C-events. They use the unsplit groups
S,R in [the reverse-degree proof](51-reverse-limit.md) with
h=8. As in [Proposition 3.116h](54-four-four.md), use only
the general degree bounds. Add the count of J-columns with
at least seven contacts in R minus one as a nonnegative form.

Since |R|=9−n≥7, this already forces both exclusive classes
to be nonempty. To exclude n=1, put

    p = |N_C(a)∖N_C(c)|,    q = |N_C(c)∖N_C(a)|.

After a swap we have p≤q. The J-columns see 8−q and 8−p
rows. Thus 2≤p≤q and p+q≤8. This gives nine cases.

## The nine tests

* For (2,2), (2,3) and (2,6) use the unsplit model with the
  counts 8−q and 8−p and exactly 2pq ordered pairs of R-rows
  without a common J-contact, as in the
  [partition proof](62-reverse-partition.md).
* For (2,4), (2,5), (3,3) and (3,4) split R into the two
  exclusive classes and the class meeting both columns.
  Apply the split reverse-degree proof directly.
* For (3,5) and (4,4) the exclusive classes partition R.
  Use the split proof with the additional projection test
  [on the two individual J-columns](63-four-balanced.md#projecting-the-two-j-columns-through-b).
  To recover the four vectors in that test, divide by the
  corresponding class size p or q. The checker clears the
  extra denominators by multiplying by lcm(p,q)². For each
  j in J, its D-neighbours are precisely the D-columns with
  no contacts in its class. Their number is at most
  8−|N_C(j)| by the total degree bound. Every row of the
  other class sees at least one such column by maximality,
  giving the lower bounds used by the test.

All nine tests give strict contradictions, so n=2.

## Actual witnesses

The two contacts from b to J are actual by Proposition 3.116c
applied to the support itself. Work from that support. All
actual C-neighbours of b lie in T, which includes x. We can
join b to all of T and complete x to H simultaneously.
No other C-event can be joined to b, because it already has
an actual contact in J. Taking a maximal extension proves
|T|=3. In any maximal extension as in the statement, all
three C-neighbours of b must therefore be precisely T.

If some y in T and j in J have no actual common B-neighbour,
join y to j in the actual support. Here y cannot be x, which
shares b with j. Complete x to H and take a maximal extension
again. Only the two rows in T∖{y} could now see b. This
contradicts n=2. ∎

Run the [checker](../search/degree30/verify_two_across.py)
with the [integer data](../search/degree30/two_across.json.gz).

    python -S search/degree30/verify_two_across.py
