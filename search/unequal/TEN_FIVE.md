# A two-percent bound between tens

**Theorem.** In a positive $(10,10,11)$ three-context GHZ realization with
$|s p_i-1|\le 1/50$ for every event in a context of size $s$, every
degree between the two tens is three or four. This applies to any
triangle-free extension in any real or complex dimension. Degree two
out of the eleven is allowed throughout the proof.

## A center and its three neighbors

Complete to a maximal triangle-free extension. Degrees cannot decrease.
Write $A,B$ for the tens and $C$ for the eleven. All degrees out of
either ten are at least three even before completion, by the
[leaf bound](../audit30/input/inputs.md) and [simplex bound](SIMPLEX.md),
since $49/500>2209/23425$. All degrees out of $C$ are at least two by
the leaf bound. The [chain bound](CHAIN.md) forbids containment of any
two lists toward the same target, since $2(49/550)>8/45$.

Suppose $a\in A$ sees at least five events in $B$. Its degrees to
$B,C$ must be exactly $5,3$. Indeed let $u,v$ be the masses of these two
lists. The [sector bound](../audit30/input/inputs.md) requires
$$
\frac{49}{500}\left(\frac1u+\frac1v+\frac1{1-u-v}\right)\le1.
$$
This fails at both $(6\cdot49/500,3\cdot49/550)$ and
$(5\cdot49/500,4\cdot49/550)$, and the left side increases with either
coordinate above these lower bounds, since the remainder is smallest.

Mark the three $C$ neighbors of $a$ with bits $1,2,4$. In $B$ and $A$
use exact masks of adjacency to these marks. In $B$ precisely five
events have nonempty masks, since an event misses $a$ exactly when it
shares a mark with $a$ by maximality. In $A$ the mask $7$ contains just
$a$ by noncontainment. For the other six nonempty masks in $A$, use
unknown counts and allow empty cells.

The five covered $B$ events have **17 possible mask multisets** up to
relabeling. To reproduce them, take five masks in $1,\ldots,7$ in
nondecreasing order. Require each bit at least twice and for each
ordered pair of different bits some mask containing the first bit but
not the second. Retain the lexicographically least vector of mask counts
over all permutations of the bits.

## Projected cell Gram matrix

Use one group per mark and one group per displayed mask with positive
or unknown count. Write $f_i$ for a group's sum of weighted event
vectors, $p_i=\|f_i\|^2$, and $P_H$ for projection onto the **entire**
context $H$. Take the real Gram matrix of $\psi$ and all $P_H f_i$
for $H=C,B,A$. This includes $f_i$ itself. As always, take real parts
after applying the projections.

* The state has norm one and product $p_i$ with each of the group's
  three vectors. Distinct groups of one context are orthogonal. Across
  contexts the unprojected product vanishes for a missing mark contact
  or intersecting $B,A$ masks.
* For every $v$ in a context span, $(v,P_H f_i)=(v,f_i)$ when $H$
  is that context. Two projections of a singleton onto the two other
  contexts are orthogonal by triangle freedom. A mark and an adjacent
  group have orthogonal projections on the third context for the same
  reason. Marks with disjoint neighborhoods in $H$ have orthogonal
  $H$ projections.
* For every mark, products with displayed groups of each other context
  sum to its mass. The products of $f_a$ with the marks sum to $p_a$.
  Also $\sum_{j}(P_C f_a,P_C f_j)=p_a$ over covered $B$ groups.
  Indeed the omitted $B$ events all meet $a$, so their projected
  products vanish, and $P_C\psi=\psi$.
* For every known-size group, the union of all such groups on each
  side, and their complements, apply the mass interval
  $50|s\|v\|^2-q|\le q$ and
  [the group inequality](PAIR_FIVE.md)
  $8(Pv,Qv)\le(q-1)\|v\|^2$. Here $v$ sums $q$ events in size $s$
  and $P,Q$ are the opposite projections. For a complement use
  $v'=\psi-v$, so $(Pv',Qv')=1-2\|v\|^2+(Pv,Qv)$.

## A linked pair for two profiles

The preceding conditions suffice for fifteen profiles. For the two
mask-count vectors `1101110` and `0111110`, the mark of bit $1$ has
exactly two $B$ neighbors $x,y$. Both are singleton groups. The mark
is their only common $C$ neighbor by noncontainment.

Append the [two-root Gram matrix](MODEL.md) of $x,y$ with opposite
contexts $A,C$. Include the three cells (private to $x$, private to
$y$, common) in each context, allowing zero vectors. Keep only the
Gram matrix and state equations. The ones used to include all cells
in the checker are presence flags. Every size-dependent scalar
inequality is discarded. Normalize the state to one by $10r=1$.
Identify the full Gram submatrix on the seven vectors
$$
f_x,\quad f_y,\quad f_{\text{mark }1},\quad
P_Af_x,\quad P_Af_y,\quad P_Cf_x,\quad P_Cf_y
$$
between the blocks. The mark is the common $C$ cell. Each full
projection is the sum of its private and common cell projections.
The two tests now give strict contradictions as well.

[ten_five.py](ten_five.py) verifies the [seventeen certificates](ten_five.json.gz)
by the integer residual rule of [MODEL.md](MODEL.md). Use coordinate
bound one for the unscaled Gram entries and $r=1/10$.
Run `python3 -B -S ten_five.py`.
