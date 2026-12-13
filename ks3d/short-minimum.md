# Excluding five short bases

**Theorem 101.1.** In a smallest real KS set of size at most
30 take an inclusion-minimal family of required bases as in
[§19](minimal-family.md). At a ray with five surviving bases
and at most three occurrences per projection class modulo
a quarter-turn, the five bases **cannot all have angular index
gaps $4,4,7$**.

This settles [Conjecture 95.2](two-pair-target.md) for a
putative record. The proof uses both values of $x$. It does
not assert that an isolated implication graph with prescribed
arcs is impossible without the rest of the KS conditions.

## The available places

Suppose all five do have these gaps. Use [§78](five-short-bases.md)
and [§90](no-eight.md). Three of the five spacings between
successive bases have a direct contact. The others are either
two doubles, with $E\le10$, or one double and one paid spacing,
with $E=9$. At $x=1$ the choice of the outer pairs must fail.
By [§92](one-per-path.md) and [§§96–98](concentrated-splits.md)
the contradictory component $J$ has two survivor pairs and
exactly three interior splits, all at a single survivor $j$.
Use one pair of $J$ on each split, preferring the pair
containing $M_j$ if present.

* If all three chosen pairs are free they cost nine places,
  leaving at most one.
* Otherwise they cost eight, leaving at most two. If two
  remain there is no paid spacing.

There is no room for a new pole in the interior of either
copy of $j$. It would cost three unless using $M_j$, and
that saving is possible only in the first case, with one
place left. A perpendicular partner of a split pole thus
has to be another split pole. At most one such pair of
lines occurs.

## Five trials with $x=0$

For target $M_i$ choose it and the four rays
$$
 W_i=(M_{i-2},R_{i-1},L_{i+1},M_{i+2})
$$
in a generic open quadrant $Q$ opposite the target as in
[§82](seven-interior.md). An original obstruction must be
a contact with one of the two outer members of $W_i$.
Between any two consecutive bases there is at most one
contact. Thus **at least three targets lack an original
obstruction**, since three of the five consecutive pairs
have spent their contact at the spacing.

Select an unpaired pole unless it is forced to zero by
one of the five choices. For perpendicular poles we can
select the pole in $Q$ as an unoriented line. The active
alternatives then lie on this line. Take the member
pointing into $Q$ in each active pair unless a choice
already meets the pair. Every added nonhorizontal ray is
compatible with the four in $Q$ and with the others added.
Only a contact with the target could spoil the trial.

There are a few harmless variations of these decisions.

* A new pole away from the splits and payments costs at
  least two, so it can only have the mate of an original.
  It is unpaired. Indeed the only possible existing partners
  away from the splits and doubles are at a payment, where
  at most one place remains. Select this pole unless its
  original already meets the pair.
* A payment has only its one free pair and possibly the
  mate of an original on the same line. It has no partner
  pole. By §82 it cannot block a trial. If forced by the
  window at a spacing endpoint, the paying ray already
  contacts a different member of the target basis.
* At a double with only one side occupied, select the pole
  disabling that side unless its original is chosen. A
  single mate therefore does nothing. A free pair there
  could obstruct only one target, since the original is an
  outer member and appears in just one window.

These choices also respect any omitted basis at a pair of
perpendicular poles. In particular we never select both poles.

## How many targets can the splits obstruct?

An unpaired split pole can always be selected except on
the line of a chosen $M_j$. At that residue no member of
a split pair in $J$ contacts any other middle member by
[Proposition 99.2](three-cut-angles.md). This applies to
either line if there are perpendicular poles there.
Any extra mate of $M_j$ outside $J$ is harmless. When
$M_j$ is selected it meets that pair, and when it is absent
the quadrant contains neither sign of its line. Indeed
then $i=j\pm1$, and one of the four members of $W_i$
is just three angular positions from $M_j$, at distance
less than $\pi/2$. Thus $-r_{M_j}$ cannot be in $Q$,
while $r_{M_j}$ would be a fifth occurrence.

If all three pairs are free and two lines are perpendicular
at another residue, [Proposition 99.3](three-cut-angles.md)
allows just one target other than $j$. Even including $j$
this gives at most two, with no further possible obstruction
at the cost of one place. This excludes the first case.

Now $M_j$ belongs to a chosen pair. At a perpendicular pair
of lines away from its residue use [Theorem 100.1](paired-middle.md).
Again no other middle member can be contacted there by
pairs of $J$. Thus, apart from any further free pair, the
splits can obstruct **at most target $j$**.

## Spending the last two places

A further free pair at a split pole is excluded by Corollary
100.2 when the other two lines are perpendicular away from
the middle residue. Otherwise use all five middle members,
which are independent by §82. Select all split poles except
the one forced to zero by $M_j$. This is possible even when
the two lines at its residue occur. Only an extra free pair
on the line of $M_j$ itself could matter. The same product
argument as in Corollary 100.2 gives a compatible member.
Here §99 gives $T<14/3$, and the other two middle heights
would have product at most
$$
 \frac{R^2}{16\cos R}<1/28<9/196<1/T^2,
 \qquad R=\pi/2-d<2/3 .
$$
There are no other alternatives to settle.

So apart from $j$, at least two targets still need an
obstruction. The only remaining possibility is **both**
original mates at a single double. Number it $u=R_0,v=L_1$.
By the window table in [§84](double-mates.md) the mates
can supply only targets 2, 3 and 4. For targets other than
$j$ the table applies for every necessary quadrant, since
none of the split pairs can obstruct these targets.

If target 3 needs the double, both mates must hit it.
By [§85](single-double.md) neither original contact
$u\perp M_1$ nor $v\perp M_0$ is then possible. Otherwise
both side targets 2 and 4 need the double, and again the
two original contacts are excluded by §84.
Hence **at least four** targets lack an original obstruction.
They must be $2,3,4$ and $j\in\{0,1\}$. But then 3 needs
both mates. For $j=0$ the central equation of §84 gives
$$
 H_{M_3}=H_{R_0}\cos\gamma\ge \frac{\sin d}{\sqrt T}
 >\frac{\sin d}{w}.
$$
Here $\gamma<\pi/2-d$ and $T\le twG<w^2$. Writing
$p=\sin d>79/100$, §80 gives instead
$$
 H_{M_3}^2\le (1/p-1)/2
 =\frac{1}{2w^2p(1+p)}<\frac{p^2}{w^2}.
$$
Reflection excludes $j=1$. This proves the theorem.

**Corollary 101.2.** Under the hypotheses of the theorem,
the number $s$ of marked positions in [§31](fifteen-tests.md)
lies between 7 and 14. At least one basis has a four-step
gap, and at least one basis has a five-step gap.

Indeed §31 excludes $s=6$ and this theorem excludes $s=5$.
The other extreme $s=15$ is the repeated word, excluded
by [§76](repeated-minimum.md). Apply the table of §31.
