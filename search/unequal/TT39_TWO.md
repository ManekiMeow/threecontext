# A 39-edge pair needs at least three exceptional pairs per side

Assume the [39-edge setting](TT39_BOUND.md), one degree-three event
per ten and all others degree four. For arbitrary probabilities,
third size and dimension, over either field, **$D\ge3$**. Thus there
are between 15 and 19 squares. This proof works in any triangle-free
extension with the indicated degrees.

Suppose $D=2$. Use the orientation and notation of the
[one-pair exclusion](TT39_ONE.md). A low list cannot be contained
in a high one, as then $\sum_{i>0} r_i=-t$ would require at least
two disjoint partners in addition to the containing row. Thus for
some $t\le a\le2$, exactly $a$ high rows have $r_i=-1$, exactly
$a-t$ have $r_i=1$, and the rest have $r_i=0$. There are $2-a$
exceptional pairs between high rows.

## At most four marks besides the low row

Use signs minus and plus for codegrees zero and three. For two
exceptional high pairs take either intersecting pairs with signs
$--,-+$ or disjoint pairs with signs $--,-+,++$. Two intersecting
plus signs are impossible here. Indeed $a=0$, so at their common
endpoint $r_i=0$ and the two entries of $h_{ij}-1$ would already
sum to four, exceeding the requirement $3-\chi_i$.

Mark the high endpoints of these pairs, adding any rows with
$r_i\ne0$ not already marked. This gives at most four high marks.
Assign $r_i$ and $\chi_i$ on them in all ways with the stated counts,
requiring $\sum\chi_i\le3-t$ on the high marks. The two endpoints
of a plus pair have $r_i$ values differing by at most one since
their lists differ by one exchange. Disjoint pairs including pairs
with the low row cannot both meet the low column.

Fill in ordinary codegrees one or two between the marks. An ordinary
pair with a common signed partner has codegree two for equal signs
and one for opposite signs by the [intersection rule](FINAL_DEFECTS.md).
The sums of $h_{ij}-1$ over the high partners of each high row must
be $3-r_i-\chi_i$. Use the outstanding sums on the high marks as
the counts of codegree-two encounters with unmarked high rows.

## The two mask groups

Every unmarked high row has $r_i=0$. Use two groups of these rows,
those in $\chi$ first and the others second. Their bit masks specify
the high marks with which they have codegree two. The mask weights
are at most two and three respectively by the high-partner sums.
Take each group's masks in nondecreasing order. Up to permutations
of the marks preserving the signed pairs, take first the least list
of $(r_i,\chi_i)$, then the least list of internal marked entries,
then the least pair of sorted mask lists, preserving all earlier
choices at each step. The ordinary degrees still needed are
$3-\chi_i$ minus the mask weight. Apply the
[initial segment rule](ONE_DEFECT.md) with groups and masks fixed.

Use the reverse count throughout. The number of exceptional partners
of the low column is
$$
t+\sum_{i<j\,\in\operatorname{supp}\chi}(h_{ij}-1)
$$
by the [same count inside the low column](TT39_HIGH.md).
All summands are nonnegative. This number is at most two, and
at most one if $a=2$, since otherwise every exceptional pair on
both sides involves a low event, contrary to that theorem.

## Arithmetic and simultaneous duals

As in [the one-pair exclusion](TT39_ONE.md), $L=HH^T$ obeys
$\det(L-\chi\chi^T)=0$ and $\det L=(\det H)^2$. Apply those tests,
then the reflection and four integer Newton steps. The counts
refer to codegrees on one side. Profiles stop before assigning
ordinary entries among the unmarked rows.

| $t$ | $a$ | Profiles | Completed codegrees | First determinant | Both | After reflection |
|---:|---:|---:|---:|---:|---:|---:|
|1|2|329|1397|74|49|6|
|1|1|681|3408|192|159|35|
|0|2|6252|11580|532|334|3|
|0|1|14955|35793|1741|1242|39|
|0|0|3525|5807|305|235|20|

All remaining determinants of $L$ are strictly positive. Use one
dual per remaining pattern on the simultaneous family of possible
columns, consisting of $\chi$ and all four-subsets of unit norm
orthogonal to $\chi$ in the $L^{-1}$ inner product.
Run `python3 -B -S tt39_two.py` for the
[integer calculations](tt39_two.py) and the
[103 duals](tt39_two.json.gz). Optional regeneration uses
`--generate`.
