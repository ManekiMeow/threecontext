# Joint relaxation for unequal context sizes

This continues the [two-root model](MODEL.md). All statements below use positive events over either field in any dimension. The unit of probability is still $t_i=10p_i$, even for sizes other than ten. All formulas use the physical orders giving the specified size triple. Write $(a,b,c)$ for the sizes of $(A,B,C)$. When a sum runs over the actual three contexts, equal sizes contribute with their physical multiplicity.

## Frame moments

[joint_density.py](joint_density.py) adds the [edge and sector rows](../audit30/base/README.md#sector-rows). For each cross edge use the conditional integrands $|g_i^*g_j|^2,t_it_j/2$ with indicator of the profile, identifying the two orientations. For each root degree use $t_i^2/2$, identifying the exchanged view and reversed degree. These coordinates have modulus at most one. The cap $t_i\le m/n$ uses the sector and singleton caps in the basic model, plus the [degree-two](SIMPLEX.md) and [degree-three](ROWCAPS.md) bounds. The products of these slacks with the other endpoint's probability, overlap square or cap slack are nonnegative. The edge block uses the complex scalars $g_i^*g_j,\sqrt{t_it_j}$ with the real inner product.

For an event $i$ and sector $B$, use the sums over its neighbors in $B$ of overlap squares, $t_it_j$, $t_i$ times overlap squares and $t_j$. Thus the multiplier of the cross pair average is $b$. For $C$ use $(a,c,b)$ and the reversed root degree. The two sectors are orthogonal. Their complement has state mass at most
$$
\min(9,b+c-9-d_B-d_C)/9
$$
since the first two sectors carry at least $(d_B+9-b)/9,(d_C+9-c)/9$. This replaces the parameter $k/9$ in the [four-column factorizations](../audit30/base/README.md#sector-rows) for that sector. No fixed dimension or uniformity enters.

Write $\delta_i=1-9p_i$. For a fixed root $i$, the sum of $100\delta_i\delta_j$ over neighbors $j$ in $B$ is at most $100(b-9)\delta_i$. Multiply each of the three pair sums by the total deficit in the omitted context, and add. This counts $100\delta_i\delta_j\delta_k$ once per edge in the triple. Its sum is at most $200(a-9)(b-9)(c-9)$ by triangle freedom, also when a total deficit vanishes.

## Counts over an intermediate event

[joint_middle.py](joint_middle.py) uses the [capacity and fan identities](../audit30/base/README.md#marginals-and-fan) with no new variables. With $i\in A,z\in B$ adjacent, a partner $j$ sharing $z$ ranges over $A-\{i\}$ or $C$. In the first case $d_C(z)\le c-|N_C(i)\cup N_C(j)|$, in the second $d_A(z)\le a-d_A(j)$. At each threshold the difference of the partial sums selects the triples with the degree at most the threshold and its upper bound larger. Use the same five marks as in the equal case. When counting first over $z$ the number of partners is $d_A(z)-1$ or $d_C(z)$. When counting first over $j$, the partner multiplier is $a-1$ or $c$, respectively. For fan, every sum over a context has multiplier its size and every sum over other members of the root context has multiplier $a-1$. In particular the $B,C$ exchange uses two different multipliers in general.

## Controls

Run `python3 -B -S control_joint.py`. The control computes these additional coordinates directly from integer Gram data for H33 and the two split examples of [control.py](control.py). It checks all equations and signs and uses integer elimination on every block. The controls supply the observed profiles, bypassing any minimality or artificial degree restriction.
