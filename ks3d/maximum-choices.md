# A conflict between distinct maximum choices

[§113](maximum-refined.md) strengthens the threshold in
Theorem 79.1 by one ray and handles two repetitions at
five real survivors.

This section works for real **and complex** dimension three until
the application to §78. Use $x=1$ and the pairs at poles in
[§12](rooted-bases.md). In each of $h$ surviving bases select
one ray of maximum probability $p_v=|\langle x,v\rangle|^2$
for unit representatives, breaking ties arbitrarily. Write
$H_v=\sqrt{p_v/(1-p_v)}$. Write $3h-c$ for the number of distinct
survivor rays, so $c$ counts repetitions beyond the first.

**Theorem 79.1.** If
$$
 n<22+2h-c ,
$$
then in a KS set two **distinct** selected rays $v,w$ must be
perpendicular or linked by an implication chain through the
pairs at poles. In particular $H_vH_w\le1$, or equivalently
$p_v+p_w\le1$. At five survivors through order 30 this holds
whenever $c\le1$.

The chain here does not need to fit any quadrant. Its internal
pairs are all at poles, even if some of their rays also occur
in surviving bases.

## Proof

If the selections are independent, failure to extend gives a
chain from a selected ray to a ray perpendicular to a selected
ray by [§12](rooted-bases.md). Take a shortest such chain over
all the selections. Implications strictly increase probability.
Shortening at the final contact also makes the product bound
strict for an indirect chain. No internal pair can contain a
selection. If the reached member is selected start there, and
if its mate is selected stop at the preceding contact.

Suppose the endpoints are the same selection $v$. Every internal
pair then has both probabilities strictly above $p_v\ge1/3$.
Lemma 12.3 requires at least eight different projective directions
of the projections onto $x^\perp$, since $H_v^2\ge1/2$.
Thus at least seven different poles support internal pairs,
with at least fourteen distinct members altogether. In each
surviving basis at most one member can be internal. The selected
member is absent and two others above $1/3$ would violate the
unit probability sum. Hence at least $2h-c$ more distinct rays
are needed. They are neither poles nor $x$. This gives
$n\ge1+7+14+2h-c$, proving the theorem.

## Consequence for five short bases

Return to the real order in [§78](five-short-bases.md). Put
$B_i=\max(H_{L_i},H_{M_i},H_{R_i})$ and $c_i=\cos d_i$.
Join consecutive bases $i,i+1$ precisely when
$R_i\perp L_{i+1}$. This graph is a union of paths since
there is at least one double. For $i,j$ distinct in one path,
in forward order along the path, cancellation gives
$$
 B_i B_j\ \ge\ H_{L_i}H_{R_j}
 =\frac{\prod_{s=i}^j c_s}{\prod_{s=i}^{j-1}\sin\delta_s}
 >1.
$$
Indeed the numerator is at least
$\cos(\sum_s d_s)=\sin(\sum_s\delta_s)$ using all five
indices in the sums, with strict inequality because the five
$d_s$ are positive. Any nonempty product in the denominator
is at most this sine.

**Corollary 79.2.** The number $k$ of direct contacts in §78
is at most three. Moreover all pairs of distinct maximum
choices with height product at most one connect different paths,
using **at most one vertex of each path** in total.

Indeed the theorem forces at least two paths, so $5-k\ge2$.
If $i,j$ as above each had such a partner outside the path,
say $u,v$ respectively, then $B_u B_v\ge\sqrt{c_uc_v}$.
This is at least the product of all $c_s$ outside the segment
from $i$ to $j$, even when $u=v$. Multiplying into the last
display gives $B_i B_u B_j B_v>1$, a contradiction.

In particular $k=3$ permits only **one** pair of maximum
choices to obstruct the extension. Both its endpoints must
actually participate. This conclusion uses the direct contacts
in addition to the separate cost of the interior cuts in §78.
