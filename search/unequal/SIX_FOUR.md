# A six with four other neighbors is the only six from its ten into the eleven

Consider a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with all directed degrees
at least three. In a ten record degrees toward the opposite ten first.
**If at least two events of one ten see six in the eleven, all such
events have type $(3,6)$.**

By the [previous result](SIX_INTO_ELEVEN.md), at most one could have
type $(4,6)$, and these are the only two types. Suppose $x,z\in A$
have types $(4,6),(3,6)$ respectively, with $T$ the other ten and
$B$ the eleven. Write
$$
Y=N_T(x),\quad Z=N_T(z),\quad U=B\setminus N_B(x),\quad
V=B\setminus N_B(z),\quad j=|Y\cap Z|,\quad h=|U\cap V|.
$$
Recall that $U,V$ are five-sets, equal to the unions of the $B$-lists
of $Y,Z$ respectively.

## Three possible intersection sizes

If $Z\subset Y$ then $V\subseteq U$, giving identical $B$-lists
at $x,z$, impossible by [merging](SIX_ACROSS.md#eleven-partitions).
Thus $j\le2$. The $7-j$ members of $Y\cup Z$ need at least $8-j$
positions in $U\cup V$ by [strict expansion](SHIFTED_HALL.md), so
$h\le 2+j$.

* For $j=0$ the $1+h$ members of $B$ seeing both roots have only
  three available positions in $T$. Since each needs at least three
  and their lists are distinct, $h=0$.
* For $j=1$ the shared member needs at least three positions, so
  $h=3$ and its list is precisely $U\cap V$.
* For $j=2$ two distinct lists require at least four positions, so
  $h=4$. Their union is $U\cap V$ and both have size three since
  the four lists of $Y$ are incomparable.

## Certificate cases

For $j=0$ group $T$ into $Z,Y$ and the remaining three, $A$ into
$z,x$ and the remaining eight, and $B$ into $V,U$ and the last
position. Use the specified root lists and forbid contacts between
$Z$ and $B\setminus V$, and between $Y$ and $B\setminus U$.

For $j=1,2$ mark the shared rows among the four lists in
[the six possible types](SIX_INTO_ELEVEN.md#four-lists-on-five-positions).
The union of the marked lists fixes $U\cap V$. After identifying
permutations preserving the four lists the counts are as follows.

| Omission masks of $Y$ | $j=1$ | $j=2$ |
| --- | ---: | ---: |
| 1, 2, 12, 20 | 1 | 1 |
| 1, 6, 10, 18 | 1 | 1 |
| 1, 6, 10, 20 | 2 | 1 |
| 3, 5, 6, 24 | 2 | 1 |
| 3, 5, 9, 18 | 3 | 3 |
| 3, 5, 10, 20 | 2 | 2 |

Keep $x,z$, the four members of $Y$ and five positions in $U$
separately. Group $Z\setminus Y$ and $V\setminus U$ separately,
then group the remainder within each context. Use the two root
lists, the $B$-lists of $Y$ and the fact that members of
$Z\setminus Y$ only see positions of $V$ in $B$. For $j=2$ the
unique member of $Z\setminus Y$ must see the unique member of
$V\setminus U$, since $Z$ covers $V$.

## Verification

Run `python3 -B -S six_four.py`. The [checker](six_four.py) uses the
[grouped Gram test](SEVEN_SHADOW.md#verification) with coordinate
bound ten on [all 21 certificates](six_four.json.gz). For a nonempty
choice of shared rows, average over one involution preserving the
grouping if available. The [independent reconstruction](audit_six_four.py)
uses marked incidence matrices, recovers the three possible intersection
sizes, verifies 251,889 ordered pairs of allowed columns and all
other scalar and matrix conditions, and compares every coefficient
of two integer expansions. The largest upper bound is
$-1159726279329393559$. Run `python3 -B -S audit_six_four.py`.

Optional regeneration uses `python3 -B six_four.py --generate`. For
the single mark on the second row in $1,6,10,20$ the numerical
proposal uses a dense matrix because the chordal solver's returned
dual had a negative eigenvalue large enough to spoil rounding.
The resulting integer certificate uses exactly the same conditions
as the others.
