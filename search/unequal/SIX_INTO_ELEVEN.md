# A six towards the eleven

**Update.** The [partition proof](SIX_ROLES.md) now excludes all six
four-row types left by the argument below. The initial reduction to
six types remains an input to that proof.

In a maximal triangle-free extension at $(10,10,11)$ with all
directed degrees at least three, let $x$ of a ten $A$ see six
members of the eleven $B$. Put $U=B\setminus N_B(x)$ and let
$Y=N_T(x)$ in the remaining ten. The following restrictions hold
for a positive realization over either field in any dimension.

* There are three or four members of $Y$. Each has exactly three or
  four neighbors in $B$.
* For four members, **at least two have degree three towards $B$**.
  Their four lists are pairwise incomparable and have empty common
  intersection. There are only six list types left.
* **At most one member of each ten can have degrees four towards
  the other ten and six towards the eleven.**

## An edge between the tens leaves a position uncovered

More generally let $x\in A$, $y\in T$ be adjacent, both with
degree at least three towards the opposite ten. Then
$$
d_B(x)+d_B(y)\le 10 .
$$
Indeed, the two lists in $B$ are disjoint. If they cover $B$,
every member of $N_A(y)$ has its $B$-list inside $N_B(x)$,
and conversely every member of $N_T(x)$ has its $B$-list inside
$N_B(y)$. By maximality all contacts between these two sets occur.
Choose three members of each, including $x,y$ respectively. Neither
$x$ nor $y$ has a private neighbor relative to the other two chosen
members of its ten, since the complete block extends over their
entire lists in the opposite ten. This contradicts the
[heavier triple theorem](THREE_BY_THREE.md) on whichever side has
at least half the mass of the six chosen events.

For the specified six at $x$, the $B$-lists of $Y$ have union $U$.
Triangle freedom gives containment, and each missing contact of $x$
in $B$ needs a common neighbor in $T$. Since $|U|=5$,
[strict expansion](SHIFTED_HALL.md) bounds $|Y|$ by four. The
edge argument bounds each list size by four.

## Four lists on five positions

Code the **omitted** positions of each list by bits $1,2,4,8,16$.
There are at most two omissions per list. The four masks are
distinct by [merging](SIX_ACROSS.md#eleven-partitions), with
bitwise intersection zero. By the [one-step bound](ONE_STEP.md)
at most one pair differs by a single bit.

Allow even a full list in this calculation, so the four-list proof
does not require the heavier triple theorem. Up to permutation of
the five positions and four rows there are 24 types. Keep $x$,
the four members of $Y$ and the five positions in $U$ separately.
Group the remainder within each context. Use the specified lists
of $x$ and the $B$-lists of $Y$. Eighteen types give integer
contradictions. The six remaining possibilities are
$$
(1,2,12,20),\quad(1,6,10,18),\quad(1,6,10,20),\quad
(3,5,6,24),\quad(3,5,9,18),\quad(3,5,10,20).
$$
They give all the asserted list restrictions by inspection. These
are necessary conditions only. For three lists the same test by
itself did not give a contradiction for any of the thirteen types.
The edge argument removes the three types with a full list.

## Two such events in one ten

Suppose $x,x'\in A$ both have four neighbors in $T$ and six in $B$.
Use $Y',U'$ for the second event. Put $j=|Y\cap Y'|$ and
$h=|U\cap U'|$. By distinctness $j\le3$, $h\le4$. At least one
member of $B$ sees both events. It has at least three neighbors in
$T\setminus(Y\cup Y')$, of size $2+j$, so $j\ge1$. A common
member of $Y,Y'$ needs at least three positions in $U\cap U'$.
Thus $h\ge3$. The $8-j$ members of the union require at least
$9-j$ positions by strict expansion, giving $9-j\le10-h$.
This forces $j\ge2$. Two distinct lists of at least three positions
inside the intersection require $h=4$, and then $j=3$.

Use the three common members separately. Their lists on the common
four positions omit a different single position each, since a full
list would give two one-step inclusions. Write $p,q$ for the
private members of $Y,Y'$ and $u,v$ for the private positions
of $U,U'$ respectively. Then $p$ must see $u$ since the lists
of $Y$ cover $U$, and must miss $v$ and all five outside positions.
Use the exchanged statement for $q$. Leave contacts from $p,q$
to the common four unspecified. Group the remaining five in $T$,
eight in $A$ and five in $B$ separately. With the two root lists
this gives the nineteenth integer contradiction.

## Verification

Run `python3 -B -S six_into_eleven.py` to [check](six_into_eleven.py)
the [nineteen certificates](six_into_eleven.json.gz). These use the
[grouped Gram test](SEVEN_SHADOW.md#verification) with coordinate
bound ten. Average under a single involution preserving the grouping
when available. Optional regeneration uses
`python3 -B six_into_eleven.py --generate`.

Run `python3 -B -S audit_into_eleven.py`. The [second check](audit_into_eleven.py)
classifies these small incidence matrices by permuting their rows
and sorting the columns. It recovers the admissible intersections
for a pair, checks all 143,038 ordered pairs of allowed columns and
the remaining scalar and matrix conditions, and compares two
integer expansions. The largest upper bound is $-3221849888475704595$.
