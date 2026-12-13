# An angle bound from the two shared projections

Use [§115](odd-lines.md) with separation seven,
$T=\tan d\ge1$, $S=\sin d$. Write $L_A,L_B,L_R$ for
the projection lines of $A,B,R_3$. Look at *all* pairs
of perpendicular poles, even those whose basis through
$x$ is not required.

**Theorem 116.1.** Suppose every such pole pair outside
the classes of $L_A,L_B,L_R$ has a side with no required
alternatives. Then in a smallest real counterexample
through 30 rays,
$$
 T S^4 < 1.
$$
In particular $T\ge 9/5$ requires another perpendicular
pair of poles supporting alternatives at both ends.

## A transversal using only three rays

Set $x=0$ and choose $A,B,R_3$. These cover the five
survivors. Use the angular representatives
$$
 -\pi/2+d,\qquad -\pi/2+d+s_3,\qquad 0
$$
of $B,-R_3,A$ respectively, where the minus reverses
only the projected direction. All are in an arc of
length $\pi/2-d$. The two shared rays have positive
horizontal product. A contact with $R_3$ on $L_A,L_B$
needs, respectively, the following heights by §114.
$$
 D_A=T(X_3+1/X_3)>H,\qquad
 D_B=T(Y_1+1/Y_1)>K.
$$
Here $H\le X_3$, $K\le Y_1$ and $X_3Y_1=S$. Thus the
three choices are independent.

Select a pole in every perpendicular pair so the active
alternatives project on these three lines only. On a
specified line select its pole direction as a horizontal
ray if the two poles exist, leaving the perpendicular
pole zero. Elsewhere disable the occupied side, using
the hypothesis. Select an unpaired pole unless one of
the three choices forces it to zero. These decisions
meet every required basis through $x$.

## Counting the pairs

By [§21](quadrant-implications.md) a shortest conflict
must run from $R_3$ to one of $A,B$, since only $R_3$
has opposite sign. Reflect to make the end $A$. Let $k$
be the number of internal pairs. There is at least one.
The first line cannot be $L_R$, since the only member
perpendicular to $R_3$ on that line is its own mate.
Consecutive lines are different by strict increase.

The only possible original members of internal pairs
are $P_2,Q_2$. Indeed the three chosen rays are excluded
by shortening. At the class of $R_3$, either or both of
$R_2,R_4$ may have the same residue, but then their lines
are perpendicular to $L_R$. Both $P_2,Q_2$ have the sign
of $R_3$, hence must be the reached member if used. Each
is perpendicular to a choice ($B,A$ respectively), so
only the **last** pair can use one.

There are already eighteen rays from $x$, the thirteen
originals and the four poles at the two blocks. The
chain costs at least $2k-1$ additional rays. The free
pair in the odd-line test of §115 costs two more. Indeed
its projection line cannot be $L_R$ either. In the first
quadrant of §115 neither sign of $R_3$ is eligible, and
reflection preserves this exclusion. Thus
$$
 n\ge19+2k,\qquad k\le5 .
$$

## The product of cosines

The first step forces height $1/D_i$ on the reached
member, where $i=A$ or $B$ is its line. By telescoping,
$H$ equals $D_i$ times the product of the cosines of the
remaining $k$ steps, including the final contact. Every
factor is at least $S$.

* If $i=B$, then $D_B/H\ge T(1+Y_1^2)/S>T/S$,
  so $T S^{k-1}<1$.
* If $i=A$, then $D_A/H>T$. For $k\le4$ this suffices.
  For $k=5$ a walk from $L_A$ to itself in five steps
  between distinct successive lines must use $L_R$.
  The cosines of the two steps there have product at
  least $S$ if the neighbouring lines differ, by the
  cosine addition formula. If every visit had equal
  neighbours, erasing all these two-step excursions
  would leave an odd closed walk on two lines without
  loops, impossible. Use a visit with different neighbours
  to save one factor.

This proves the inequality. At $T=9/5$ the increasing
quantity $T S^4$ is $59049/56180>1$.
