# A constraint at every orthogonal frame

The frame used in this argument may be chosen anywhere in real three-space.
Write $e(T)$ for the number of bases of the ray set all of whose **nine**
overlaps with the three axes of a frame $T$ are nonzero.

**Theorem 18.1.** If the real ray set is KS, then

* $e(T)\ge4$ for every frame missing at least one of its axes from the set.
* If all three axes are present, let $J_i$ count bases with two full-support
  members and a third member lying in the plane normal to axis $i$.
  Then $e(T)+2J_i\ge4$ for each $i$. If $e(T)=0$ and $J_i=2$, the two
  plane members must have opposite signs of their coordinate ratios.

*Proof.* There are four choices of signs for the coordinates modulo simultaneous
reversal. After a choice of signs, select every ray **other than the axes** whose
nonzero coordinates all have the same sign. The result is independent, since two
supports of size at least two intersect and their common terms can be taken positive.

Every basis through a single axis has exactly one selected member among the other
two. A mixed basis has one member in a coordinate plane and two with full support.
If the plane member is selected, the other two are excluded. Otherwise their
projections onto that plane are both on a line with like signs. When oriented to
have positive projections, the omitted coordinates must have opposite signs, so
exactly one is selected. All other bases except the frame itself have full support.
In such a basis the three rays have different sign choices, so exactly one of the
four choices misses the basis.

If the frame is absent, all four choices must be missed somewhere among the
full-support bases. If it is present, select axis $i$ and remove the selected
members in its perpendicular plane. Only the $J_i$ mixed bases can be lost in
addition to the original misses. Each is lost in two sign choices, those that
selected its plane member. This gives the second claim, including the sign
condition at equality.

In particular for a basis $T$ in a putative real record of size at most 30, the
three inequalities above hold together with

$$
h_i=e(T)+J_j+J_k\ge5,\qquad \{i,j,k\}=\{1,2,3\},
$$

by [Theorem 17.1](four-basis-minimum.md). These count different obstructions.
For instance when $e=0$ every $J_i$ must be at least two, and at most one
can equal two.

## What this implies when five bases survive

Fix a ray $x$ with $h_x=5$. Call the five bases avoiding all its neighbours
the surviving bases. Count their fifteen members **with multiplicity**.
Orient them to have positive overlap with $x$, and project into $x^\perp$.
An angle class consists of directions equal modulo a quarter-turn. A single
surviving basis has three distinct classes, by the obtuse-angle argument in §12.

**Proposition 18.2.** At any class containing at least two occurrences, the
two horizontal lines of that class must occur as rays and form a basis with $x$.
Up to cyclic rotation the multiplicities of oriented directions in a class of
size $k$ are

| $k$ | four successive directions |
|---|---|
| 1 | $(1,0,0,0)$ |
| 2 | $(1,1,0,0)$ |
| 3 | $(1,1,1,0)$ |
| 4 | $(1,1,1,1)$ |
| 5 | $(2,1,1,1)$ |

The following consequences use only incidences.

1. A surviving ray occurs in at most two surviving bases. Their union has
   **at least thirteen distinct rays**.
2. If two surviving bases intersect, some frame $T$ through $x$ has $e(T)=0$.
   The two poles of this frame have respectively three and two incidences with
   the surviving bases, counted with multiplicity.
3. If a neighbour of $x$ is adjacent to members of two different surviving bases,
   it belongs to a triangle with $x$. Even one contact to a shared ray suffices.

*Proof.* Complete $x$ by the two horizontal lines of a class to a frame $T$.
Then $e(T)=5-k$. For $k\ge2$ Theorem 18.1 forces the frame.

Each generic quadrant hits at most four of the five bases, by §12. Its three
quarter-turns together with itself hit fifteen occurrences, so their counts
are $4,4,4,3$ in some order. Move the four boundaries simultaneously past a
class with oriented counts $n_0,n_1,n_2,n_3$. The count changes in the four
quadrants are $n_{i+1}-n_i$ cyclically. Either they are all zero, or just
one is $+1$ and one is $-1$. Thus the counts in a class differ by at most
one and the larger values are consecutive. This proves the table.

Only a class of size five can contain a repeated ray. There cannot be three
such classes, since then every surviving basis would use exactly the same
three angles modulo a quarter-turn. By the reconstruction in §12 these permit
only four different bases. Thus there are at most two repeated occurrences.
For size five the table also gives the split $3+2$ on the two unoriented
lines. The last assertion follows by taking the frame through $x$ and its
specified neighbour.

## A graph test beyond the local count

These consequences can be used without computing angles. For a graph vertex
$x$ with five triangles disjoint from $N(x)$, list their vertices with
multiplicity. At every neighbour $z$ outside triangles through $x$, at most
one list entry can be adjacent to $z$. At each triangle $x,y,z$, the counts
of entries adjacent to $y,z$ must differ by at most one, since they are the
sums over alternate positions in the table. Any duplicated entry requires
a $3+2$ triangle. If there are two duplicates they require **different**
such triangles. This test assumes the full orthogonality graph.
