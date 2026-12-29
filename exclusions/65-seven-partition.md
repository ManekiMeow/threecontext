# The two opposite columns partition seven rows

**Theorem 3.116n (integer certificates).** Suppose x in C sees
only b in B and b sees just J={a,c} in A. Then the C-neighbourhoods
of a,c are **disjoint, of sizes three and four** in some order,
and every one of these seven contacts is actual. Every missing
contact between J and C has an actual common neighbour in B.
This holds in (10,10,10) over ℝ or ℂ in all dimensions.

## Reduction

As in [Theorem 3.116m](64-two-across.md), complete x to H=A∖J,
then take a maximal triangle-free extension. Set

    S = N_C(b)∖{x},   R = C∖({x}∪S),   D = B∖{b}.

Now |S|=2, |R|=7. Write p and q for the numbers of rows
meeting only a and only c respectively in J. The other 7−p−q
members of R meet both. By Theorem 3.116m we can order the
columns so that 1≤p≤q and p+q≤7. There are twelve possibilities.

## Excluding eleven possibilities

Use the [reverse-degree proof](51-reverse-limit.md) as in
Theorem 3.116m with the new sizes of S,R.

* For p=1 and q in {1,2,5,6}, use the unsplit model with
  J-column counts 7−q and 7−p and 2pq ordered pairs of R-rows
  without a common J-contact.
* For (1,3), (1,4), (2,2), (2,3) and (2,5), split R into the
  nonempty classes of sizes p, q and 7−p−q.
* For (2,4) and (3,3), supplement the split model with the
  reflection, contraction and individual column tests of
  [Theorem 3.116l](63-four-balanced.md). The class meeting
  both is now present. Its rows contribute to both column
  degrees and prohibit both J-contacts at every adjacent
  D-column. Each exclusive class still recovers its individual
  J-column by averaging. A D-column sees j in J if and
  only if it misses all C-neighbours of j, by maximality.
  Thus each row in the other exclusive class must meet some
  such D-column.

Only (3,3) needs two stages. First assume some column of
H or D sees at most two rows of C. Add the count of such
columns minus one as a nonnegative form. The contradiction
implies that **all** columns of A and B have at least three
C-neighbours, since b sees three and both J-columns see four.
A column seeing eight in C would then have no neighbour
in the opposite context by triangle freedom, which is impossible.
The second test with C-degrees restricted to three through
seven gives a contradiction as well.

## Passing to actual contacts

Only (3,4) remains. By Theorem 3.116m every member of R
has an actual contact in J. Its unique contact is therefore
actual. The same theorem supplies actual B-witnesses for
the missing J-contacts at x and S. If a missing J-contact at
a member of R had no actual B-witness, add that edge to the
actual support. Complete x to H and take a maximal extension
again. This gives a member of R seeing both columns, contrary
to the result just proved. ∎

Run the [checker](../search/degree30/verify_seven_partition.py)
with the [integer data](../search/degree30/seven_partition.json.gz).

    python -S search/degree30/verify_seven_partition.py
