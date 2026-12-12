# A 31-ray lower bound with freely chosen complex phases

Take any basis $T$ in a qutrit ray set. Use its rays as coordinate axes. Write $D_i$ for the
two-coordinate rays in the plane missing coordinate $i$ and $U$ for the rays with all three
coordinates nonzero. Call a ray in $U$ a **corner** if it is unbiased to $T$, so that all
three squared overlaps equal $1/3$. Its three coordinates can carry arbitrary phases.

**Theorem 10.1.** Suppose every perpendicular pair inside $U$ contains exactly one corner.
Then a KS set has at least **31 rays**. At 31 it is the Conway–Kochen configuration up to
unitary equivalence. There are no a priori restrictions on the magnitudes or phases in the
planes, or on the noncorners of $U$.

Equivalently, a KS set on at most 30 rays must have, **at every basis**, an exterior edge whose
ends are both unbiased to that basis or both biased. The [phase-grid result](phase-grids.md)
handles the case where every exterior ray is unbiased. Here mixed triangles are allowed and
play the central role. The proof uses two binary choices per corner and the geometry of the
three planes. It does not require the computational minimum in a finite coordinate grid.

## What survives deletion

Keep $T$ and discard rays lying in no basis. These can always receive zero. Distinct planes
$D_i$ have no edges between them, and within a plane orthogonality is a matching. The exterior
graph is bipartite, so every exterior basis incidence uses a plane ray and an exterior edge.

For a corner $s=(s_1,s_2,s_3)$ choose $|s_i|=1$. If a basis contains $s$ and a ray in $D_i$,
the latter must be perpendicular to the projection of $s$ into that plane. Its plane
partner, **if present**, is that projection. The third ray of the basis is

$$
L_i(s)=(s_1,\ldots,-2s_i,\ldots,s_3).
$$

Indeed it is orthogonal to the plane ray and $s$. Call this third ray a leaf of type $i$.
It is orthogonal to only one possible corner. Equality in the triangle inequality for the
three terms of moduli $2,1,1$ fixes its corner uniquely. Thus the exterior graph is a union of
stars. Write $C$ for the number of corners, $H$ for the number of leaves, $K$ for the number
of pairs in the three planes and $M$ for the number of unpaired plane rays. The retained order is

$$
n=3+2K+M+C+H .
$$

An unpaired plane ray survives only in a mixed basis, so has coordinate magnitudes $1:1$.
A pair with no perpendicular contact to the exterior can be discarded. Given a colouring of
the remainder, select one member if the normal
axis is zero, and neither otherwise. Hence each remaining pair has a ratio of coordinate
magnitudes $1:1$ (balanced) or $1:2$ (tilted, in one order or the other).

## The constraint at one selected axis

Select axis $i$ and put $D_i$ to zero. The other planes $D_j,D_k$ are active. First consider
the case where all rays have real coordinates of the forms just derived. For each corner
record in each plane $\ell$ the sign $s[\ell]$ of the ratio of the two coordinates in that
plane. The three signs have product $+1$. The ordered pair $(s[j],s[k])$ identifies the
corner, so there are four possible cells.

A balanced pair in an active plane gives a binary choice. Say it **allows** a corner if the
selected member is parallel to its projection there. We can impose any allowed sign in each
active plane. If a pair is missing we may add it for this test, since a colouring of a superset
restricts to a colouring. The four corner cells are now allowed in both planes, blocked in both,
or mixed. Call the mixed cell blocked in $D_j$ and allowed in $D_k$ $X$, and the other $Y$.
Use $X_\ell$ as shorthand for the presence of the leaf $L_\ell(X)$, including its corner.

In $D_j$, order coordinates as $(i,k)$. The projections of $L_k(X)$ and $L_i(Y)$ have
respective ratios $-2X[j]$ and $-Y[j]/2=X[j]/2$. They are orthogonal. Write $T_j^i(X[j])$
for the presence of this tilted pair. The superscript matters. Reversing the active axis
reverses the sign labelling the same tilted pair.

**Lemma 10.2.** With these fixed balanced choices, failure to colour is equivalent to

$$
\big(X_k\ \land\ Y_i\ \land\ T_j^i(X[j])\big)
\quad\lor\quad
\big(Y_j\ \land\ X_i\ \land\ T_k^i(Y[k])\big).                 \tag{1}
$$

*Necessity of avoiding the two conflicts.* A mixed corner is zero. Its type $i$ leaf, if
present, must be one since the third ray lies in the inactive plane. The type $k$ leaf of $X$
must also be one since its plane $D_k$ allows $X$, so the perpendicular plane ray is zero.
Likewise the type $j$ leaf of $Y$. The two pairs of incompatible projections in (1) each
force opposite choices on a single tilted pair.

*Sufficiency of avoiding them.* Select the corner allowed in both planes if present. For every
zero corner select the leaves that its bases require. These are precisely the leaves just
described and the type $i$ leaf of the doubly blocked corner, if present. The latter is
compatible with the other type $i$ leaves and has the same blocked sign as $X$ in $D_j$,
so its projection never conflicts with $L_k(X)$. Likewise in $D_k$. The only possible tilted
conflicts are therefore (1). Complete unused pairs arbitrarily. This proves the equivalence
when the active balanced pairs are present and a sufficient colouring test when they were added.

## Reducing arbitrary phases to signs

A **phase class** of a plane is the phase of a coordinate ratio modulo sign. Use cyclic
ratios $s_3/s_2,s_1/s_3,s_2/s_1$, whose product is one. Each class can have one balanced
pair and two tilted pairs. The two tilted pairs correspond to the two signs at the
larger-magnitude end of the ratio. A leaf has its corner's phase classes.

Fix a selected axis $i$. In each active plane choose an arbitrary unit representative of every
phase class and replace ratios in that class by their signed real magnitudes relative to the
representative. For example $-2u$ becomes $-2$ if the representative is $u$. This preserves
orthogonal pairs since the perpendicular ratio to $r$ is $-1/\bar r$. The two active signs
determine a real corner and its leaves. In the inactive plane every value is zero. Thus one
can always pull back a successful real colouring at this particular axis. To be explicit,
each original plane pair receives the choice of its image, each corner and leaf the value of
its image. Every mixed basis has the required sum, including type $i$, where just the corner
and leaf have to be complementary. Identifications among different stars cause no conflict
because there are no edges between them. The real image for this test includes the balanced
pairs used by the stars and can be completed with all three balanced pairs.

Assume the original set is KS, with $n\le31$. The following three counts apply.

1. **$C\ge4$ and $H\ge6$.** In a fixed two-plane reduction every balanced choice must fail.
   Every cell can be made mixed and both mixed cells must be present by (1). Moreover, each
   of the four choices needs a type $j$ or $k$ leaf in the appropriate mixed cell. Each such
   leaf serves just one choice, since its type specifies which plane allows its corner and
   which blocks it. Thus $H_j+H_k\ge4$ for the original counts by type. Sum over the three
   possible selected axes. It follows that $2K+M\le18$.
2. **Each plane has a balanced pair.** If $D_k$ has none, activate it with $D_j$.
   Give all unpaired plane rays zero. A corner can be blocked only in $D_j$. Select the
   unblocked corners and, at blocked corners, all present type $i$ and $k$ leaves. These
   choices meet every mixed basis. They cannot conflict in $D_k$ since only type $i$
   leaves require a tilt there. In $D_j$ a conflict between the two types would require
   opposite blocked signs within the same class. Only one sign per class is blocked.
3. **At least two planes have a class containing all three pairs.** Otherwise activate two
   planes lacking such a class. In each class with a balanced pair choose the sign so the
   blocked sign has no tilted pair of the conflicting kind in (1). This is possible since at
   least one tilt is missing. Again set unpaired plane rays to zero. In a class without
   a balanced pair no corner is blocked. Select
   all corners blocked nowhere. The proof of Lemma 10.2 still works class by class. A required
   leaf along the other active type could conflict with a type $i$ leaf only in its blocked
   plane, and the necessary tilt there is absent. Two required leaves heavy on the same axis
   never ask for opposite members of one tilted pair. This gives a colouring.

4. **Each plane contains a tilted pair.** If $D_k$ has none, activate it with $D_j$ and
   use the two-plane reduction with balanced pairs completed. Only the first term of (1)
   can hold. The four choices force four different type $k$ leaves and four different
   type $i$ leaves. Activating $D_k$ with the other plane forces four of the remaining
   type as well. This gives $H\ge12$ and $K\ge7$ by counts 2 and 3, exceeding 31.

If every plane represented at least two classes, counting even unpaired rays as representing
their class, counts 2–4 would require $2K+M\ge7+7+4=18$. Thus $C=4,H=6$.
With just four corners any two have opposite ratios in at least two planes. Otherwise in
two active planes one could choose representatives to put them in the same cell, contrary
to count 1. The cyclic product then gives identical ratios in the third plane. All corners
therefore have the same phase class in each plane. So do their leaves and all retained
plane contacts, a contradiction.

Thus one plane has a single represented class. We can now choose
representatives consistently for **all three** planes. Fix its representative and those of
the second plane. Whenever a corner uses represented classes in all three planes, its third
class is uniquely determined by the second and conversely. Choose its third representative
to make the product one. For a corner with fewer represented classes, complete the signs
locally to product $+1$. A missing class has no plane contact, and no other corner needs that
choice. This maps the entire graph and its triangles into one real configuration of at most
the same order. Every balanced pair in a plane maps to the same real pair, so even the
unpaired rays have images there. Any colouring pulls back. In this image all three balanced
pairs occur. There are no extra leaf-to-leaf edges in the image. For equal heavy coordinates
one term dominates, and for unequal ones the signed sum of $2,2,1$ cannot vanish.

## Counting the real leaves

Apply (1) in the real image. If a corner has no leaf of type $i$, make it $X$, then $Y$, with
axis $i$ selected. The other leaf types $k$ and $j$ at that corner are forced, respectively.
Hence every corner has at least two leaves, giving $H\ge8$ in the image. At least two planes
have both tilts by count 3 and the third has at least one by count 4.

Consequently the image has at least eight plane pairs. Its order is at least

$$
3+2(8)+4+8=31 .
$$

This proves the bound, including configurations in which the reduction identifies vertices.

## Equality and the construction

At equality no deletion or identification has occurred. In fact all corners have the same
phase class in each plane. To see this, recall that any choice of representatives on **any two**
active planes has to give four different occupied cells. Thus any two of the four original
corners have opposite ratios in at least two planes. Otherwise in two planes one can choose
the signs to put both corners in the same cell. The cyclic product then gives identical
ratios in the third plane. A diagonal unitary makes one corner all positive and the other
three real. The leaves follow, and every retained plane pair contacts the exterior, so those
pairs are also real.

There are eight plane pairs and two leaves at each corner. Label the plane with one tilt
$D_3$ and choose signs so $T_3^1(+)$ is present. Then $T_3^2(-)$ is present. For selected
axis 1 put $j=2,k=3$ in (1). For $X[3]=+$ the second term is impossible, forcing $X_3$
and $Y_1$. With axis 2 the signs reverse, forcing type 3 at all remaining corners and
type 2 at the plus corners. Thus the leaves are exactly

| corner ratio $s[3]=s_2/s_1$ | leaf types |
|---|---|
| $+$ | 2 and 3 |
| $-$ | 1 and 3 |

These are the rays in [the stored 31-ray example](found_sets.json). They also give an immediate
construction proof. With axis 1 selected, if $X[3]=+$ the first term of (1) holds, and otherwise
the second holds. Axis 2 reverses the signs. With axis 3 selected, the two mixed cells have
the same sign in plane 3, hence share one other leaf type. Both active planes have both tilts,
so (1) holds again. Every choice fails.

This recovers the six labelled versions (three choices of the single-tilt plane, two choices
of its tilt) inside the height-two integer grid for this pattern. The larger numerical and
certified grid studies and the rigidity result address different hypotheses.
[Trandafir and Cabello](https://doi.org/10.1103/PhysRevA.111.052204) ·
[Donahue](https://github.com/0thernes/kochen-specker-extremal-lab/blob/main/paper/ks-minimum.md)
