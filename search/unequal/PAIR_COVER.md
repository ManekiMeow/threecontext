# Every pair in a ten misses at least four events

[Replay](pair_cover.py) · [Two certificates](pair_cover.json.gz) · [Independent check](audit_far_cover.py)

**Theorem.** Take any positive three-context GHZ realization in any
dimension over either field. In any triangle-free extension, choose
$x,y$ in one context $A$ with $p_x+p_y\ge1/9$. Among the events
of the other two contexts at least four see neither $x$ nor $y$.
No degree assumption is needed.

This applies to every pair in a ten since the other eight events
of that ten each have probability at most $1/9$. The number of
positions where the two binary neighborhood rows **agree** is at
least five. Indeed, if none sees both endpoints the
[direct far-pair bound](FAR_COVER.md) already gives five misses.
Otherwise count at least one common neighbor in addition to the
four misses.

At $(10,10,11)$, any two rows of a ten therefore have union size at
most 17 and Hamming distance at most 16 across the two partner
contexts combined. With $d$ denoting total degree, they have at least
$d(x)+d(y)-17$ common neighbors. For instance, total degrees nine
and ten require at least two common neighbors. This includes the
low-degree branch.

## Proof by two small Gram matrices

Write $a,b$ for the numbers of misses in $B,C$, ordered with $a\le b$.
A counterexample has $(a,b)$ bounded componentwise by $(0,3)$ or
$(1,2)$. In each partner context divide the remaining events by
the subset of $\{x,y\}$ that they see. Group each nonempty mask
as one group of arbitrary size, possibly zero. When $a=0$ the
common group of $C$ must be empty. Every $B$ event then sees at
least one endpoint, so a common neighbor in $C$ would be orthogonal
to the whole of $B$ and hence to the state. Remove that group.

Use singleton groups for $x,y$ and for the missed positions, padding
unused positions with zero vectors and projections. Group the rest
of $A$ together. Prescribe contact to $x,y$ according to the masks.
Two groups on opposite sides $B,C$ whose masks intersect are
orthogonal by triangle freedom. Leave all other cross entries free.
Empty groups cause no difficulty since their vector and projection
are both zero.

Use precisely the [projection Gram proof](FAR_COVER.md#three-small-gram-tests-for-the-counting-bound),
with the same scalar inequality $9(p_x+p_y)\ge1$. The upper bounds
include the residual allowance at coordinate bound ten.

| Miss limits | Matrix order | Ordered column pairs checked | Integer upper bound |
| --- | ---: | ---: | ---: |
| $(0,3)$ | 37 | 3,721 | $-711690732805285210$ |
| $(1,2)$ | 46 | 5,184 | $-211302959595725460$ |

Run `python3 -B -S pair_cover.py` and `python3 -B -S audit_far_cover.py`.
The second program rebuilds the group table, checks every projected
product and equation, identifies the principal matrix and compares
two expansions of each integer certificate. It also checks the
three earlier far-pair tests. Optional numerical generation uses
`python3 -B pair_cover.py --generate`.
