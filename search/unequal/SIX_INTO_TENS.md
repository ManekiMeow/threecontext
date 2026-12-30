# At most one six into either ten

**Theorem.** Suppose a positive $(10,10,11)$ realization over either
field in any dimension has a maximal triangle-free extension with all
directed degrees at least three. Across **all 42 directed degrees
pointing into ten-event contexts**, at most one can be six. Hence if
there are $e$ events with a six, at least $e-1$ of them see six members
of the eleven. If no six points into the eleven, exactly one six must
occur, by [Theorem 1.19](JOINT_FIVE.md#exclusion-of-degrees-three-through-five)
and the [upper degree bound](SEVEN_SHADOW.md).

By the [triple theorem](UNIQUE_TRIPLE.md), at most one six starts in
the eleven. By the [opposite-direction exclusion](SIX_ADJACENT.md),
at most one occurs between the tens. We show that these two possibilities
cannot coexist.

## A six starting in the eleven

Let $x\in A$, the eleven, see six members of the ten $B$. In the
remaining ten $T$ its neighbors are $Y=\{y_1,y_2,y_3\}$ with
$N_B(y_i)=U\setminus\{b_i\}$, where $U=\{b_1,b_2,b_3,b_*\}$
is precisely the set missed by $x$. By the
[common-neighbor result](SIX_COMMON.md), exactly two events of $A$
see all of $Y$. Every event of $A$ seeing two of $Y$ sees all three
by maximality. Those seeing only $y_i$ within $Y$ form a class $D_i$
of size one or two and meet $U$ just at $b_i$.

Suppose $z$ is also a six between the tens. Its neighbors in $A$
are a triple $Z$ by the [three-neighbor result](SIX_ACROSS.md).
The three lists of $Z$ in the target ten of $z$ are distinct subsets
of the four positions $V$ missed by $z$, of size at least three.
Thus $l=2$ or $3$ lists are triples, each omitting a different
position, with one full list if $l=2$.

## Both sixes point to B

Here $z\in T\setminus Y$, since members of $Y$ see just three in $B$.
In particular $x\notin Z$. The two four-sets $U,V\subset B$ have
nonempty intersection. Otherwise every member of $Z$ would see all
of $Y$ by maximality, contrary to the bound of two. Put $h=|U\cap V|$.

As in [the disjoint-triples calculation](SIX_DISJOINT.md), record
which of the $h$ common positions are omitted by some list in $Y$
and which by some list in $Z$. The remaining omissions use distinct
private positions of each four-set. This time the two triples are
in different-sized contexts, so the pair of masks is ordered. We
identify simultaneous permutations of the common positions.

| Number $l$ of triple lists in $Z$ | $h=1$ | $h=2$ | $h=3$ | $h=4$ |
| --- | ---: | ---: | ---: | ---: |
| 2 | 4 | 7 | 6 | 2 |
| 3 | 4 | 5 | 5 | 2 |

Keep $x,z$, the members of $Y,Z$ and the positions of $U\cup V$
separately. Group the remainder in each context. Use the specified
lists of the two roots and the six lists in $B$. A member of $Y$
sees a member of $Z$ precisely when their lists in $B$ are disjoint,
by maximality. All 35 tests give strict contradictions.

## The second six starts in B

Here $z\in B$ and $V\subset T$. If $z\notin U$, then $x\in Z$,
so $Y\subset V$. Every member of $Z$ sees at least three out of
the four positions in $V$, thus at least two of $Y$ and therefore
all of $Y$. This again contradicts the bound of two.

* If $z=b_*$ then $V$ misses $Y$ entirely.
* Otherwise take $z=b_1$ by relabeling. Then $V\cap Y=\{y_1\}$.
  The members of $Z$ seeing $y_1$ are exactly $D_1$, since they see
  $b_1$ and cannot see $y_2$ or $y_3$. At most two do, so one of
  the triple lists in $Z$ must omit $y_1$. Label it first. Each
  remaining member misses $U\setminus\{b_1\}$ by triangle freedom.

These two possibilities and the two values of $l$ give four more tests.
Keep $x$, the three members of $Z$, the positions of $Y\cup V$ and
the members of $U$ separately. Group the rest within each context.
Use the two complete root lists, the $B$-lists of $Y$, the $T$-lists
of $Z$ and the stated forbidden contacts. All four tests exclude
their cases.

## Verification

Run `python3 -B -S six_into_tens.py` to [check](six_into_tens.py)
the [39 certificates](six_into_tens.json.gz) by the
[grouped Gram test](SEVEN_SHADOW.md#verification) with coordinate
bound ten. All groups have size at most seven. Average under one
involution preserving the displayed data where available. Optional
regeneration uses `python3 -B six_into_tens.py --generate`.

Run `python3 -B -S audit_mixed.py`. The [second check](audit_mixed.py)
reconstructs the first classification by paired incidence counts
and the second by the rows missed by $z$. It independently reconstructs
the specified contacts, checks all 587,922 ordered pairs of allowed
columns and the other scalar and matrix conditions, and compares
two expansions of each certificate. The largest upper bound is
$-2134687950571676209$.
