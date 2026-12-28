# Spectral inputs for the three unequal triples

Let $F$ be the sum of the three full context projections, and
$Q=\sum_{X\ne Y}\operatorname{tr}(P_XP_Y)$ the sum of squared overlaps
over ordered cross-context pairs, using the full projections.
The following bounds hold in **every dimension**, real or complex.

| Sizes | $Q$ at most | $F$ strictly below on the state complement |
|---|---:|---:|
| $(10,10,11)$ | $22$ | $41/20$ |
| $(10,10,12)$ | $22$ | $41/20$ |
| $(10,11,11)$ | $89/4$ | $9/4$ |

The bounds on $Q$ are sharp for the rank and triple-trace relaxation.
For realized contexts, the [principal-plane argument](Q_UPPER.md)
gives $Q<22-1/75$ for the first two rows.
For the third row that relaxation permits an eigenvalue $\sqrt5$ of $F$
off the state, exceeding $41/20$. This matters for the positive operators
used in both the root-word and the coupled matrices.

## Shared bookkeeping

Write $N$ for the event count. On the state complement the three
projections $A,B,C$ have their ranks reduced by one, and
$\operatorname{tr}(ABC)=-1$ by triangle freedom. Put $S=2(A+B+C)-3I$.
The full first three power traces are $N,N+Q,N+3Q$.
Subtract the state contribution $3^j$ from the $j$th trace. On the
complement of dimension $D$ this gives
$$
\operatorname{tr}S=2(N-3)-3D,\qquad
\operatorname{tr}S^2=4Q-8N+9D,\qquad
\sum_s s^2(3+s)=2(N-27).
$$
Here $-3\le s\le3$ ranges over the eigenvalues of $S$. Use
$f(x)=x^2(3-x)$, $g(x)=x^2(3+x)$ for the costs at $-x,x$.

Choose a reference dimension $d$ for the complement, padding by zero
projections if necessary. Keep the highest $d$ eigenvalues. List their
negative magnitudes $u_i$ and positive parts $v_i$ in decreasing order
and pad by zeros. Put $x=u_1$, $y=u_2$, $v=v_1$, and $w=\sum(u_i^2+v_i^2)$.
On each discarded position write $m=3+s$ and put
$$
e=\sum m,\qquad P=\sum m(3-m)^2,\qquad
\Delta=\sum m(6-m).
$$
Then $4Q=8N-9d+w-\Delta$. If $x>0$ the discarded entries are at most
$-x$, so $P\ge x^2e$ and $\Delta\ge(3+x)e$. If $e\le3$ also
$P\ge e(3-e)^2$.

**Compression rule.** On any top eigenspace of dimension at least the
largest reduced rank, compress all three projections. Enlarge each positive
contraction to a projection of its original rank on a space containing
its range. The sorted eigenvalues of the new reflection sum increase
weakly, by total amount equal to the sum of $3+s$ over the removed
positions. This follows by trace and min-max. The total increase in
positive parts plus the total drop in negative magnitudes is that same
amount, even across zero. This controls the cost of transferring any
partial-sum comparisons back from the enlarged projections.

## Two ten-event contexts

Write $r=1,2$ for the surplus of the third context and take $d=18+r$.
The reduced ranks are $9,9,9+r$. The kept eigenvalues sum to $-r-e$.
For their ordered lists,
$$
u_r\ge1,\qquad
r+v\le\sum_{i=1}^{3+r}u_i,\qquad
v_1+v_2\ge x-1-e. \tag{1}
$$
If $r=2$, also $\sum_{i=1}^4v_i\ge x+y-2-e$ whenever $y>0$.

For the first two claims compress to $d$. Generically the ranges of
$I-A,I-B$ intersect in an $r$-space $K$. Their images in the quotient by
$K$ are complementary nine-spaces, and the image of the range of $I-C$
is the graph of an isomorphism $T$ between them. The original reflection
sum on $K$ has compression at most $-I$. For a largest positive eigenvector,
write its quotient image as $p+Tq$. Take $H$ spanned by $p,q$. The inverse
image of $H\oplus TH$ has dimension $2h+r$, where $h=\dim H\le2$.
It contains that eigenvector and meets the three complementary ranges
in dimensions at least $h+r,h+r,h$. Hence on that space the trace of the
negative reflection sum is at least $r$. The remaining at most $3+r$
positions must supply trace at least $r+v$ by the variational trace bound.
If there is no positive eigenvalue the claim already follows from the first.
General position follows by perturbation of bases, and the inequalities
pass to limits and only improve on undoing compression.

For the last two claims compress to $d-k$ for $k=1$ or $2$ with $k\le r$.
After enlargement the $A,C$ and $B,C$ intersections each contain $k$
dimensions. Generically their sum has dimension $2k$ inside $C$.
The reflection sum has compressed trace at least $2k$ there since the
three projection traces are at least $k,k,2k$. Again take limits.
The compression cost is $e+3k-\sum_{i\le k}u_i$ when the $k$ removed
kept entries are negative. This gives the stated comparisons.

### Bounds for the large negative entries

If $r=2$ then $y<2$. Otherwise, with $z=x+y-2$, Jensen on the top four
positive parts gives
$$
10\ge f(x)+f(y)+x^2e+\tfrac34(z-e)_+^2
\ge 4(4-z)+\tfrac34 z^2\ge32/3,
$$
using $x^2\ge3z/2$ and $f(t)\ge4(3-t)$ on $[2,3]$.
For $r=1$, if $y\ge2$, compress instead to $d-2=17$.
The $A,C$ and $B,C$ intersections there each have dimension at least two
and generically span four dimensions in $C$. The same proof gives a
contradiction with budget eight. Thus $y<2$ in either case.

For $2\le x\le3$, use $h(t)=2g(t/2)=3t^2/2+t^3/4$.
The last inequality in (1) gives
$$
P+\sum g(v_i)\ge x^2e+h((x-1-e)_+)\ge h(x-1)
$$
by convexity and $x^2-h'(x-1)=(3-x)^2/4$. For $r=2$ this shows
$$
2(y-1)\le f(y)-2\le8-f(x)-h(x-1)
=3(3-x)^2(x+1)/4 . \tag{2}
$$

### Total overlap

If $x<2$ every kept cost dominates its square, so $w-\Delta$ is at
most the budget $6+2r$. Otherwise separate the largest negative entry
and, for $r=2$, also the second. The other negatives still cost at least
their squares. Put $j(t)=t^2+t^3/4$. By (1),
$P+\sum (g(v_i)-v_i^2)\ge j(x-1)$ as above. Hence
$$
w-\Delta\le6+2r+x^2(x-2)-j(x-1)-(r-1)y^2(2-y).
$$
Here $x^2(x-2)-j(x-1)=3-(3-x)(3x^2+5)/4$.
When $r=2$, $1-y^2(2-y)=(y-1)(y^2-y-1)\le y-1$ and (2) bounds
this by $(3-x)(3x^2+5)/4$. Thus $w-\Delta\le10+r$ and **$Q\le22$**.

### Largest positive entry

Suppose $v\ge a=11/10$. If $x\le2$, write the first $r$ negative
magnitudes as $1+t_i$, with $0\le t_i\le1$. Their costs are at least
$2+2t_i$ each. Every remaining negative magnitude is below one, since
$g(a)+2r+2>6+2r$. The next three sum to at least
$a-\sum t_i$ by (1). By convexity of $f$ on $[0,1]$ use its tangent
at $a/3$, of slope less than two. The total cost is at least
$$
g(a)+2r+3f(a/3)=6+2r+26/1125,
$$
impossible.

Suppose $x>2$. For $r=2$ reserve the cost of $y\in[1,2)$, at least two.
The remaining budget in either case is at most eight. Up to $x=1+a$,
$f(x)+g(a)>8$. For $1+a\le x\le3$, the first two positives cost at
least $g(a)+g((x-1-a-e)_+)$ by (1), since $x-1\le2a$. Adding $P$
covers the loss from $e$ as $x^2\ge g'(x-1-a)$ on this interval.
But
$$
f(x)+g(a)+g(x-1-a)-8=3(x+1)(31-10x)/100>0 .
$$
Thus $v<11/10$, giving the claimed **$F<41I/20$** off the state.

## One ten-event context

Take $d=19$ and reduced ranks $9,10,10$. Now $4Q=85+w-\Delta$ and
the total cost is ten. Already $g(3/2)>10$ gives **$F<9I/4$** off
the state. To prove $w-\Delta\le4$, the needed comparisons are
$$
v_1\ge1-e,\qquad
\sum_{i=1}^{3k+1} v_i\ge 1+\sum_{i=1}^k u_i-e\quad(k=1,2). \tag{3}
$$
After compression to 19, this follows from the same quotient argument
as (1), now with the **original** ranges of $B,C$ meeting in a line.
The quotient image of $A$ is a graph. For $k$ negative eigenvectors
use the span of their $2k$ components in the first quotient summand.
The lifted space has dimension at most $4k+1$ and compressed trace at
least one. Fewer negative entries only reduce the required number of
positions. The compression rule then gives (3).

### Bounding $x$ in terms of $e$

We prove $x<2$ always, $x<8/5$ if $1/2\le e\le2/3$, and $x\le3/2$ if
$e\le1/2$. Suppose $x\ge3/2$. Define
$$
H_x(b)=f(x)+b(3-b)^2+4g((x+1-b)/4).
$$
For $0\le e\le3-x$, (3) and Jensen give $10\ge H_x(e)$. On this
interval $H_x$ is concave in $b$, since its second derivative is
$6b-12+g''((x+1-b)/4)/4\le0$.
For $e\ge3-x$, instead use
$$
10\ge f(x)+x^2e+4g((x+1-e)_+/4)\ge H_x(3-x).
$$
Indeed the middle expression is convex in $e$ and at $3-x$ has
derivative $(3-x)^2/4$.

* On $2\le x\le3$ both $H_x(0)$ and $H_x(3-x)$ exceed ten.
  Therefore $x<2$.
* On $8/5\le x\le2$ both $H_x(1/2)$ and $H_x(2/3)$ exceed ten.
  Therefore $x<8/5$ if $1/2\le e\le2/3$.

For the first bullet both functions are concave in $x$ on the indicated
interval, so check the endpoints. For the second, both increase with $x$,
as $f$ does on $[0,2]$.

Finally let $e\le1/2$ and $3/2<x<2$. Up to $b=1-x/3$ the first
positive part is at least $1-b\ge x/3$ when $e=b$. By (3), convexity
gives
$$
10\ge f(x)+b(3-b)^2+g(1-b)+3g(x/3)=f(x)+4+3g(x/3)>10.
$$
This uses tangents at $1-b$ and $x/3$ for the four positive parts.
At the endpoint $b=1-x/3$ the displayed lower bound equals $H_x(b)$.
For $1-x/3\le b\le1/2$ use concavity of $H_x$ and
$H_x(1/2)>H_{3/2}(1/2)=10$. This proves all three assertions.

### Total overlap

If $e\ge1/2$, the kept costs dominate $3-x$ times the squared
magnitudes. The marked contribution obeys
$P+(3-x)\Delta\ge9e$ by the bounds above when $x>0$.
If $x=0$, the kept entries are all nonnegative and their costs already
give $w\le10/3$ without using the marked bound. Otherwise
$$
w-\Delta\le (10-9e)/(3-x)\le4
$$
by $x<8/5$ on $[1/2,2/3]$ and $x<2$ thereafter.

Suppose $e\le1/2$. There is at most one negative magnitude above
one. Otherwise $f(x)+f(y)\ge4$ and (3) gives positive cost at least
$g(1-e)+6g(1/3)$, since $v_1\ge1-e\ge1/3$. Adding $P$ gives a total at
least $4+4+6g(1/3)>10$.
Write $h(t)=t^2(1+t)$. The positive parts satisfy
$\sum h(v_i)\ge h(1-e)+3h(x/3)$ by (3) and $1-e\ge x/3$.
Here $3h(x/3)\ge x^2(x-1)$ because $x\le3/2$. Consequently
$$
10-2(w-\Delta)
= P+2\Delta+\sum h(v_i)-\sum u_i^2(u_i-1)
\ge P+2\Delta+h(1-e)\ge 2 ,
$$
using $e(3-e)^2+g(1-e)=4$ and $h(1-e)=g(1-e)-2(1-e)^2$.
This proves **$Q\le89/4$**.

## Sharpness and a warning about the old cap

The following examples concern projections only, with the state
removed. Adjoin a common state to obtain the full $Q$. No individual
triangle-free event bases are asserted. A trine plane carries three
rank-one projections with pairwise overlaps of modulus $1/2$, triple
trace $-1/8$ and sum $3I/2$.

* For ranks $9,9,9+r$ take eight trine planes, a line shared by $A,C$,
  a line shared by $B,C$, and $r-1$ further lines for $C$ only. The
  triple trace is $-1$ and $Q=22$.
* For ranks $9,10,10$ take seven trine planes, one line shared by $B,C$,
  and a four-space with projections of rank two as follows. In that
  space take two perpendicular unit axes $l,n$ and three unit vectors
  $r_i$ at angles $120^\circ$ in the perpendicular plane. Denote by
  $r'_i$ their common quarter-turn. Projection $i$ has orthonormal basis
  $l/2+(\sqrt3/2)r_i,\sqrt{7/12}\,n+\sqrt{5/12}\,r'_i$.
  Their sum has eigenvalues $3/4,7/4,7/4,7/4$. The whole reduced spectrum
  of $S$ therefore has nonzero entries $-3/2,1/2,1/2,1/2,1$.
  This gives cost ten, hence triple trace $-1$ by the power-trace
  expansion for real projections, and $Q=89/4$.
* To test the frame cap for ranks $9,10,10$, take eight trine planes
  and a three-space carrying $aa^*,I-bb^*,I-cc^*$ with real unit
  vectors. Set $b^*c=\lambda=(3-\sqrt5)/2$. Choose $a\perp b-c$
  with $(a^*b)^2=1/(2-\lambda)$, possible since this is at most
  $(1+\lambda)/2$. The added triple trace is
  $1-(2-\lambda)(a^*b)^2=0$. On $b-c$ the sum of the three projections
  equals $1+\lambda$. On its complement, subtracting $2I$ from that sum
  gives trace $-\lambda$ and determinant $-(1+\lambda)+2/(2-\lambda)$.
  The two eigenvalues before subtraction are $1+\lambda,\sqrt5$.
  Thus the old cap $41/20$ fails even with exact ranks and trace.

For the larger cap an easy integer replacement in any Gram test is the
operator $9I-4F+3\psi\psi^*$, positive by the table and zero on
the state. As with the ten-event exclusion, these are inputs to a
certificate. They do not prove an exclusion by themselves.
