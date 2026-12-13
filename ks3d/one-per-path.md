# Exactly one survivor pair on each direct path

**Theorem 92.1.** Under [§90](no-eight.md), every
contradictory component $J$ for the choices $L_i,R_i$
contains **exactly two** survivor pairs, one on each of
the two paths of direct contacts in §79.

Thus the component itself gives an insoluble pair problem
using only two surviving bases and pairs at poles. The two
survivors need not be the ones witnessing the separate
maximum-choice test of §79.

## Nonconsecutive vertices on a path

Write $C_J=\prod_{i\in J}\cos d_i$ using just the survivor
pairs. Suppose two survivor pairs in $J$ are on one path.
Take two consecutive among these in path order, say $i,j$.
Let $B$ be the product of the cosines of the intermediate
survivors, none in $J$. The contacts along this segment give
$$
 \prod_{s=i}^{j-1}\sin\delta_s
 =H_{R_i}H_{L_j} B\ge B/T\ge B C_J^2 .
$$
But $B C_J^2$ is at least the square of the product of all
five cosines, strictly larger than $\sin^2(\sum_s\delta_s)$
by §79. Thus the segment is a **single** direct contact.
Write $\delta$ for its positive angular excess. We have
$T\ge1/\sin\delta$.

## A doubly split interval

Some survivor in $J$ must have both copies split. Otherwise
each contributes at most one secant to $T$, even with
several cuts in its one split copy. Their product is less
than $1/\sin\delta$. Fix such a doubly split interval of
length $d$, and put
$$
 c=\cos d,\qquad e=\pi/2-d-\delta,\qquad
 P_r(e)=\cos^r((\pi-2e)/r).
$$
By §83 at most three splits occur in total. Outside this
interval the remaining survivors therefore contribute at
most $\sec e$ to $T$.

The two copies of the interval and the two copies of the
direct spacing of width $\delta$ have total length $\pi-2e$.
In the full list there are at most three distinct interior
cuts in these four arcs. Only the line of the middle member
can cost two, all others cost three including their poles.
None of these places overlaps a payment, and $E\le10$.
After inserting the boundaries we have at most seven pieces.
Consequently
$$
 c^2 T\le P_7(e)\sec e,\qquad
 c\le P_7(e)(1-\tan d\tan e).
 \tag{1}
$$
Here we used concavity of log cosine for the first inequality
and $\sin\delta=\cos(d+e)$ for the second.

In fact $d>\pi/4$. Otherwise (1) implies
$\tan e\le (1-c)\cot d=c\tan(d/2)\le\tan(\pi/8)$.
But then $c\le P_7(e)\le\cos^7(3\pi/28)<1/\sqrt2$.

## An independent lower bound by pinning

Fix the middle member of this survivor, deleting its pair
but keeping all other pairs. Its own line adds at most one
cut to the four arcs. Even allowing all other intervals
their full squared secants, the pinned ratio of §81 is at most
$$
 Q=P_8(e)\sec^2 e .
$$
This also bounds $c^2 T$ by (1). We claim
$$
 1-2c^2\le Q .
 \tag{2}
$$
If $Q\ge1$ this holds. Otherwise the remaining pairs are
soluble, so the middle height squared is at most $Q$ by
the forced-choice argument. Write $h,l$ for the squares
of the end heights. We have $hl=c^2$ and $h,l\le c^2 T\le Q$
by §77, giving $h+l\le Q+c^2/Q$. Thus
$$
 Q\ge\frac{1-c^2}{h+l+2c^2}
 \ge\frac{1-c^2}{Q+c^2/Q+2c^2}.
$$
Clearing factors gives $(Q+1)(Q-1+2c^2)\ge0$, as claimed.

## The two inequalities are incompatible

For $r=7,8$, the logarithmic derivative of $P_r$ in $e$ is
$2\tan((\pi-2e)/r)<1$. Since $\tan d>1$, the right side
of (1) decreases with $e$ wherever positive. Hence
$$
 c\le P_7(0)<483/1000=:a,\qquad \tan d>9/5 .
$$
Also $P_8(0)<532/1000=:b$. Put $z=\tan e$ and
$F=(1+z/2)/(1-z/2)$. Here $z<5/9$ by (1).
Since $\exp(e)\le\exp(z)\le F$ by logarithmic
differentiation, (1) gives
$$
 \sin e<c\le aF(1-9z/5).
$$
The right side decreases and at $z=1/3$ is less than
$1/\sqrt{10}$, so $z<1/3$.

But now
$$
 2c^2+Q\le 2a^2F^2(1-9z/5)^2+bF(1+z^2)<1 ,
$$
contradicting (2). For the strict inequality, subtract
the upper bound from one and multiply by $(1-z/2)^2$.
Expansion gives a polynomial bounded below by
$$
 0.0014+0.213z-0.098z^2-1.092z^3-0.245z^4 ,
$$
positive for $0\le z\le1/3$ by bounding the last three
powers by $z/3,z/9,z/27$. This excludes any two survivors
on the same path. [§91](two-active-bases.md) gives the
matching lower bound of two.
