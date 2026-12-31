# Why changing only the fourth moments fails on both routes

Take four copies of a loopless $k$-regular contact graph $F$, with
contacts only between different covers and adjacent labels. Suppose
adjacent labels have $h>0$ common neighbours. Consider also the
[six-sector lift](../shared/route_b_lift.md) with arbitrary within-sector
bijections. Use $m=1$ for the original graph and $m=3$ for the lift.

**Hypothesis.** Keep the pair moments $p=1/(mk)$ on contacts and the
triangle moments $p/h$ on every triangle in a single original block.
For the lift, we do not need to prescribe the moments of triangles
spanning different blocks. These data include the first three orders
of the previous unital counterexamples. No symmetry, even within
blocks, is required of the fourth moments.

**Test.** Suppose that for some $a$ the bipartite double cover of
$F[N(a)]$ is connected. A [rank-constrained table](README.md) with
the specified lower moments requires
$$
 h^2>mk,\qquad
 \frac{4(h^2-mk)}{\gcd(h^2,4mk)}\ \Big|\ k.                         \tag{1}
$$

## Proof

Use two copies $x,z$ of label $a$ in distinct covers. In the lift,
choose the block $0013$ and its sectors $(1,0),(2,1)$, with cover
numbers starting at zero. The only common neighbouring sectors are
$(0,0),(3,3)$ in that same block, by [direct enumeration](angles.py).
Thus the only nonzero middle vectors for $x,z$ are indexed by the
two remaining copies of $N(a)$ in the block. Each has length $p$
by the repeat condition. In either remaining cover the $k$ vectors
sum to zero, since the identity vector has squared norm $p_{xz}=0$.
Divide them by $p$ to get unit vectors in a real plane.

Consider an edge $b,c$ between these two copies of $N(a)$.
Read the same fourth moment at the opposite endpoints $b,c$.
The middle vectors for $x,z$ there, normalized to unit length, each
have correlation
$$
 \gamma=\frac{p/h}{p\sqrt p}=\frac{\sqrt{mk}}{h}
$$
with the normalized identity vector. This is impossible for $\gamma>1$.
For $\gamma=1$ the vectors coincide and connectivity makes a zero sum
impossible. Otherwise put $\theta=\arccos\gamma$. In a plane their
mutual correlation is either $1$ or $\cos(2\theta)$. The same
correlation holds on the original edge by cyclicity and the equal
normalizations.

Identify the plane with $\mathbb C$. Starting from one unit vector,
along every edge we can rotate by $0,2\theta$ or $-2\theta$. By
connectivity all unit vectors are powers of $u=\exp(2i\theta)$ up
to a common rotation. A zero sum of $k$ of them gives an integer
polynomial $f(u)=0$ with $f(1)=k$ after removing negative powers.
As $u$ is nonreal, its primitive quadratic polynomial is
$$
 \frac{h^2 X^2-(4mk-2h^2)X+h^2}{\gcd(h^2,4mk)}.
$$
It divides $f$ in the integers by Gauss's lemma. Evaluating at one
gives (1).

## The unital family

In the [Hermitian unital graphs](../shared/unital.md) let
$A=(q+1)(q^2-1)$, $k=2sA$, $h=q^2s$, with
$4s=2^{\lceil6\log_2(q+1)\rceil}$. The local graph is $h$-regular.
Its nonconstant eigenvalues are $O(h/\sqrt q)$ by (5) there, so
for sufficiently large $q$ it is connected and nonbipartite. This
is equivalent to connectivity of its bipartite double cover.

The divisor in (1) is
$$
 \frac{4H}{g},\qquad H=s q^4-2mA,\qquad g=\gcd(s q^4,8m A).
$$
The odd part of $H$ is coprime to $k$, since $s$ is a power of
two and $q$ is coprime to $A$. For large $q$, $s>2mA$ so the
power of two dividing $H$ is exactly the power dividing $2mA$.
Consequently the odd part of $H$ is at least $H/(2mA)>8mA\ge g$.
It cannot divide $gk$, as (1) would require. This excludes the
proposed repair in both families for all sufficiently large $q$.

## Sixth powers

For the sixth-power graphs the local graph at zero is the
multiplicative Cayley graph on the sixth powers with generators
$H\cap(1+H)$, here writing $H$ for that subgroup. The [check](angles.py)
reaches the whole subgroup by walks of a single common length,
which implies the required connectivity. The last two columns give
the required divisor. None divides $k$.

| Prime | $k$ | $h$ | Original | Lift |
|---:|---:|---:|---:|---:|
| 1801 | 300 | 29 | 2164 | $\gamma>1$ |
| 1933 | 322 | 36 | 487 | 55 |
| 2089 | 348 | 47 | 7444 | 4660 |
| 2281 | 380 | 39 | 4564 | 508 |
| 2341 | 390 | 44 | 773 | 383 |
| 3457 | 576 | 65 | 14596 | 9988 |

The finite [rational witnesses](../shared/multiplier.md) have varying
triangle moments. The uniform triangle test alone does not exclude
those lower-order data. See the [three-cycle obstruction](cycle.md)
for a different hypothesis which allows variable triangle moments.

## No uniform blow-up repairs the data

Replace each label by $t$ independent copies, joining two sets of
copies completely when the two original labels contact. One can
also apply the six-sector lift after making these copies. Prescribe
the same uniform lower moments as in the hypothesis, now with degree
$tk$ and codegree $th$ before the lift. The local double cover stays
connected. Put $B=th^2-mk$. By (1), $B>0$ and
$$
 4B\mid tk\gcd(th^2,4mk),\qquad B\mid mtk^2.
$$
Multiplying by $h^2$ and using $th^2=B+mk$ gives
$$
 B\mid m^2k^3.
$$
This bound is independent of the number $t$ of copies.

For the six multiplier patterns the [divisor enumeration](angles.py)
leaves only $k=380$, $t=380m$ as candidates. Both $m=1$ and $m=3$
then fail (1) itself.

For the unital family first cancel $s$ from $B\mid mtk^2$ to obtain
$$
 tsq^4-2mA \mid 4mtsA^2.
$$
Multiply by $q^4$ and reduce modulo the left side. This would give
$tsq^4-2mA\mid 8m^2A^3$, impossible for large $q$ because the left
side is at least of order $q^{10}$ and the right side is of order
$q^9$. The exclusion holds simultaneously for all positive integers
$t$ and both routes.

## The two finite witnesses with varying triangle data

The actual [finite tables](../shared/multiplier.md) at $1801,3457$
also cannot be repaired by changing the fourth moments, for a
different local reason. Use endpoints with labels $0,1$ in different
covers and one further cover. Write $T_y=k\tau(0,y,1)$ for the
stored triangle entry. Normalize each nonzero middle vector to length
one and take the identity direction as horizontal. The horizontal
coordinate is $\sqrt k\,T_y$. Hence the remaining coordinate is
$$
 \pm \sqrt{1-k T_y^2}.
$$
Completeness requires exactly zero vertical sum. This condition
uses no symmetry of the fourth moments or of the sign choices.

The [integer check](finite.py) reads the triangle entries directly.
When $T_y=N_y/D$, enclose $D$ times the vertical magnitude between
$\lfloor\sqrt{D^2-kN_y^2}\rfloor$ and that integer plus one.
At 1801 the 29 terms fall into six groups of equal magnitudes.
Enumerating the possible signed counts in each group gives absolute
sum of the rounded integers at least $6099901$. The total rounding
error is less than $29$, so the absolute vertical sum exceeds
$6099872/6000000000>0.001$. At 3457, even 33 copies of the smallest
lower bound exceed 32 copies of the largest upper bound. The absolute
vertical sum is larger than $0.443$.

These strict gaps also exclude perturbations with total absolute
change in the vertical magnitudes below the respective bounds.
The argument leaves open larger changes to the first three orders.
