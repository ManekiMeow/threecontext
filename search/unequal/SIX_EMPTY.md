# The three remaining events must all see a noncentral position

[Integer replay](six_empty.py) · [Certificates](six_empty.json.gz) · [Independent check](audit_empty.py)

Consider a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with all directed
degrees at least three. Assume an event $x$ of the eleven $A$ sees
six positions $W$ in a ten $B$. Use [the companion partition](SIX_COMPANION.md).
In the other ten $T$ write $Y=N_T(x)$ and $R=T\setminus Y$. The
four members of $B\setminus W$ are $b_1,b_2,b_3,b_*$. Exactly three
events $E$ in $A$ miss all of $Y$, and these are exactly the
neighbors of $b_*$ in $A$.

**Every member of $E$ sees at least one of $b_1,b_2,b_3$.**
Consequently their three lists in $E$ cover $E$. Each such list
has size one or two by the [four-position bound](SIX_COMPANION.md#the-four-positions-missed-by-the-six).

## Proof

Suppose $f\in E$ misses all three positions. Besides $b_*$, it
must see at least two members of $W$. By the [list bound](SIX_RIM.md)
it sees exactly two, say $u,v$, and $F=N_T(f)$ has size three.
Indeed the $T$-lists at its neighbors in $W$ are distinct subsets
of $R\setminus F$ of size at least three. Three such lists in at
most four positions would violate [uniqueness of the triple](UNIQUE_TRIPLE.md).

The two lists therefore have union $P=R\setminus F$ of size four.
Up to relabeling, one misses position 0 of $P$, and the second
either misses position 1 or has all four. The extra neighbors
$J=N_T(b_*)\setminus Y$ lie in $P$ by triangle freedom at $f$.
By the [projected simplex bound](SEVEN_LABELS.md), $|J|\le1$.
For either pair of lists the three possibilities are

* $J$ empty,
* one position missed by one of the two lists,
* one position in both lists.

In the two-triple case we may exchange the two lists. These six
cases cover all choices.

Specify the contacts from the [partition table](SIX_RIM.md) at
$Y,x,b_*$ and between the three pairs $D_i$ and $B\setminus W$.
The companion $c$ of $x$ misses $B\setminus W$. Mark the full lists
of $f$ and the $T$-lists of $u,v$. Separate $F$ and split $P$
according to membership in the two lists and in $J$. Every member
of $J$ misses $E$ by triangle freedom and misses $c$ by the
[disjointness of $J$ and $K$](SIX_COMPANION.md).
No other contacts are needed. Average over simultaneous permutations
of the three indices and the exchange of $u,v$ if it preserves the
specified contacts. This uses only relabeling of the inequalities.

The [grouped projection test](SEVEN_SHADOW.md#verification) gives
six strict integer contradictions with coordinate bound ten. Run
`python3 -B -S six_empty.py`, followed by
`python3 -B -S audit_empty.py`. The latter recovers the six cases
from 100 choices on four labelled positions, reconstructs the
contacts starting with 31 individual events, checks 219,815 ordered
column pairs and compares two arithmetic expansions. The largest
integer upper bound is $-279611690946368771$. Numerical regeneration
is optional with `python3 -B six_empty.py --generate`.

## Reduction to a matching

By Hall's theorem either there is a matching of $E$ to the three
$b_i$, or two of the $b_i$ have the same singleton list in $E$.
In the latter case the last $b_i$ sees exactly the other two members
of $E$, since the three lists cover $E$ and none has size three.
This leaves just two tests if the matching case permits all
off-diagonal contacts to remain unspecified.
