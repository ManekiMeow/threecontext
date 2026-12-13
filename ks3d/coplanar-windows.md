# Four coplanar rays cost distance-seven targets

Keep the repeated five-letter word with projection classes of size
at most three, in angular order modulo 15. We use $h$ as in
[§46](repeated-budget.md), counting strictly positive opposite pairs
in triple classes. Let $D$ be the set of **distinct** positions at
the ends of nonnegative distance-seven pairs other than these $h$.
By Lemma 33.2,

$$
L=10-2h-|D|\ge0 .
$$

Take any family of extra rays which are mates of survivor rays at
poles and each block three targets in §46. Let $f$ count these
extra rays. In this note we need only the three-target list there,
which applies on the lines of double and triple classes.

**Lemma 48.1.** We have $f\le L+h$. If $f\ge3$, then at least
two of the five non-neighbouring basis pairs have no nonnegative
distance-seven pair.

## Signs in a coplanar window

By §46 a mate of an outgoing member at $s$ reaching three targets
contacts $s-2,s-1,s+1$. For an incoming member it contacts
$s-1,s+1,s+2$. Thus it is normal to the four consecutive rays
$a,\ldots,a+3$ including its own mate $s$. Distinct normals give
windows sharing at most one ray. In particular their starting
positions cannot be one or two steps apart.

Let $\theta_j,H_j$ be the projection angles and heights. All four
members obey $H_j=H_s\cos(\theta_j-\theta_s)$. Take two indices
$j<k$ in the window with $k-j=2$ or 3. Of the three distance-seven
pairs between their bases, only

$$
\{j+5,k-5\}
$$

can have nonnegative inner product. Indeed the inner product of
$j$ with $v=k+5$, using representatives of unit horizontal length
and orthogonality at $k,v$, is

$$
\cos(\theta_v-\theta_j)-
\frac{\cos(\theta_j-\theta_s)}{\cos(\theta_k-\theta_s)}
\cos(\theta_v-\theta_k)
=\frac{\sin(\theta_v-\theta_s)\sin(\theta_j-\theta_k)}
       {\cos(\theta_k-\theta_s)}<0 .
$$

Here $v$ is at most seven steps after $s$. Six steps span less
than $\pi$ since three span strictly less than $\pi/2$ (§31).
Seven are needed only for an incoming $s=a+1$, in which case the
first four span exactly $\pi/2$. The reflected calculation gives
the negative sign for $k$ with $j-5$.

## Counting on a cycle

The distance-seven pairs form a 15-cycle. For the three choices
of $j,k$ above, the only possible nonnegative edges form the path

$$
a+12,\quad a+5,\quad a-2,\quad a+6 .
$$

Call its middle edge marked. There is one distinct marked edge for
each of the $f$ windows. No two marks are two edges apart on this
cycle since a double step of seven changes a window start by just
one modulo 15. Hence runs of marks have length one or two, with
at least two unmarked edges between runs.

For each run take its edges and one edge on each side. These lists
are disjoint. Label each edge by its unordered basis pair. The
labels repeat with period five. Each listed edge is the only
possible nonnegative pair for its label by the window calculation.
Thus a label appearing twice in the lists must have **no**
nonnegative pair.

Let $m$ count labels with no nonnegative pair. Then $L$ is $2m$
plus the number of positions incident to two edges counted in $D$.
For $m\le1$ there are at most $5+2m$ listed edges, since only
missing labels may occur more than once. There are at most two
runs. With two runs a missing label occurs at most twice, as each
list has length at most four. This leaves at most six edges, so
both runs have length one. Thus $m\le1$ implies $f\le2$.

* If $m=0$ only one run is possible. With one mark its three
  listed edges either include an opposite pair counted in $h$
  or give two doubly counted positions. With two marks the four
  listed edges contribute at least two to $h+L$. Indeed if just
  one is counted in $h$, two others are consecutive.
* If $m=1$, then $L\ge2\ge f$.
* If $m\ge2$, then $L\ge4$. The starting positions of the windows
  are at least three apart, so $f\le5$. At five they are exactly
  three apart and the marks on the distance-seven cycle are also
  equally spaced by three as a set. All fifteen edges are then
  listed, so $m=5$.

This proves the lemma, including the possibility that two lists
impose incompatible requirements on a single pair of bases.
