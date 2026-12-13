# How much can a split affect the middle tests?

Use [§98](concentrated-splits.md) in the real order with five
short bases. Index by $j$ the survivor with **all three**
splits of $J$. Call the position modulo a quarter-turn of
$M_j$ its middle residue. Set
$$
 d=d_j,\quad w=\sec d,\quad A=\tan d,\quad t=(1+w)/2,
 \qquad G=\cos^3(d/3),\qquad T=T_J .
$$
The hypothesis always includes the order bound $n\le30$.

**Lemma 99.1.** We have
$$
 33/20<w<3,\qquad w\le T\le twG,\qquad
 G\le (2+1/w)/3 .
$$

The single cut on one copy gives a gain at most $t$. The
other copy has three pieces, giving at most $wG$ by concavity
of log cosine. This is at least $t$, since inserting a cut
increases a cosine product. The bound on $G$ is the triple
angle estimate of [§87](complementary-cuts.md). The upper
bound on $w$ is [§94](three-copies.md).

Suppose $w\le33/20$. At most five pole lines occur in $J$
by the count of §98, which only needs three splits. Thus an
endpoint conflict back to itself through pole pairs alone
would require $T\ge64/27$, whereas
$$
 T\le (w+1)(2w+1)/6<64/27.
$$
Without such a conflict the combined crossings of §94 give
$1\le tG^2$, since the other survivor is unsplit. But
$$
 (w+1)(2w+1)^2-18w^2=(w-1)(4w^2-6w-1)<0 .
$$
This proves the lemma.

## Contacts with a different middle member

At a split let $s$ be the distance of its residue from the
nearer end of the $j$ interval. Use
$$
 u=\tan s,\qquad U=Au,\qquad
 F=\frac{\cos s\cos(d-s)}{\cos d}=\frac{1+U}{1+u^2}.
$$
For either of the two perpendicular lines at this residue,
and either orientation, contact of a member $y$ of a pole
pair in $J$ with $M_i$, $i\ne j$, requires
$$
 \frac{4B_i u(1+B_i u)}{1+u^2}\le H_y^2\le T,
 \qquad B_i=\cot d_i>A . \tag{1}
$$
Indeed the horizontal magnitude is the sine of one of the
two arcs between residues modulo a quarter-turn. This arc
includes at least $s$ and one of $\theta=a_i,b_i$. Divide
$\sin^2(s+\theta)$ by $H_{M_i}^2$ and use the square
identity of [§81](both-copies.md) with $B_i$ in place
of $A$. In particular $4UF<T$.

**Proposition 99.2.** No split pair in $J$ at the middle
residue can contact $M_i$ for $i\ne j$.

Here $s=\min(a_j,b_j)$, so $u\ge A/(1+T)$ by the
end-height ratio in [§80](two-interior-cuts.md). Inserting
this split first and the other two afterwards gives $T\le Ft^2$.
Thus a contact would imply
$$
 4(w^2-1)< t^2(1+tw),\qquad
 16(w-1)<(w+1)(1+w(w+1)/2).
$$
The difference of the left and right sides of the latter
inequality is concave and positive at $33/20$ and $3$.

## When all three split pairs in the component are free

**Proposition 99.3.** Suppose no split pair of $J$ contains
$M_j$. If two split lines are perpendicular, their pairs in
$J$ together can contact **at most one distinct** $M_i$ with
$i\ne j$.

The three free pairs cost nine, leaving at most one place.
There are no further interior lines on the ten copies, even
outside $J$. Pin $M_j$ as in [§92](one-per-path.md).
Inserting its line makes at most six pieces in the two
$j$ copies. All other copies cancel their denominators.
Thus $Q=G^2$ bounds both the pinned ratio and $T/w^2$.
Equation (2) of §92 gives
$$
 1-2/w^2\le G^2\le (2+1/w)^2/9 ,
$$
so $w<12/5$.

For the two perpendicular lines use their common $s$ and
$F$. The singly cut copy gives exactly this gain as an
upper bound, so
$$
 w\le T\le wFG,\qquad
 U\ge U_0=1/G-1\ge(w-1)/(2w+1).
$$
If there were two different targets, choose the smaller
$d_i$ of the two. Then $B_i>\cot((\pi/2-d)/2)=w+A>kA$
with $k=21/10$, using $w<12/5$. By (1),
$$
 \frac{4k U(1+kU)}{1+U}<wG .
$$
The left side increases, so $4kU_0(1+kU_0)<w$. This is
impossible since, writing $z=w-33/20\in(0,3/4)$,
$$
 4k(w-1)(2w+1+k(w-1))-w(2w+1)^2
 =\frac{1056+57755z+26600z^2-10000z^3}{2500}>0 .
$$
