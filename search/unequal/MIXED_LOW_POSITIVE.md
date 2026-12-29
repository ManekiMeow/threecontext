# Quantitative expansion using only positive direct overlaps

**Theorem.** In any positive GHZ realization take two contexts $A,B$
of arbitrary sizes, with third context $C$ also arbitrary, in any
real or complex dimension. Write $f_i$ for the event vectors weighted
so each context sums to the state. For nonempty $S\subset A,T\subset B$
write $v=|A\setminus S|, m=|B\setminus T|$. If $v,m\ge1$ and
$v+m\le10$, except for $(v,m)=(9,1),(1,9)$, then
$$
\boxed{\sum_{i\in S,\ j\in T}\max(0,\operatorname{Re} f_i^* f_j)
> 1/10000.} \tag{1}
$$
This strengthens [strict expansion](SHIFTED_HALL.md) to the positive
part of the overlaps, and gives an explicit margin.

* From a ten to any side of size $b$, each set of $k$ rows for
  $2\le k\le8$ has **at least $k+1$ columns** with some entry
  $\operatorname{Re} f_i^*f_j>1/(10000k(b-k))$ in these rows.
  Otherwise put all such columns into a set of size $k$ and use
  its complement as $T$ in (1).
* Between two tens, retaining only entries **strictly larger than
  $1/250000$** still gives all these strict expansions and a
  perfect matching. Indeed $k(10-k)\le25$. For nine rows take
  $m=8$ in (1), with $9\cdot2<25$ entries. Each row or column
  has a retained entry by the state equation and the
  [probability floor](TT_HIGH_STRICT.md). This covers all Hall sizes.
  Here the threshold is on the state-weighted real overlaps.
* The unthresholded [positive support](TT_POSITIVE.md) has at
  least **24 entries** going from any ten to any other context,
  by the low-degree estimates below.

## A stable form of the middle Hall estimate

Use the notation of [strict expansion](SHIFTED_HALL.md), in particular
$[u,w]=9\operatorname{Re}(u^*w)$, $|u|^2=[u,u]$, $q_i=9p_i$.
Suppose (1) fails, so the positive sum in bracket units is at most
$E=9/10000$. Write $U=B\setminus T$,
$X=\sum_{i\in S} f_i$, $Y=\sum_{j\in U}f_j$, $d=|X|^2$, $u=|Y|^2$.

First let $m=1,v\le8$. Then $d\ge1$ by the probability cap. Restrict
$X$ to the sum $X'$ over actual neighbors of the sole column $b\in U$.
If $P$ projects onto $C$, triangle freedom makes $X'$ orthogonal
to the entire support of $Pf_b$. Thus
$$
d-E\le [X,Y]=[X',(I-P)f_b]
\le\sqrt{d(q_b-q_b^2/9)}\le\sqrt{8d/9},
$$
impossible. The transposed case is identical.

Otherwise shrink $S,T$ to have $v+m=10$ with $2\le m\le5$ after
interchange. This is possible since each context has size at least
nine, and shrinking only decreases the positive sum. We have
$$
d\ge m-1,\qquad m-1-2E\le u\le m
$$
by $d-E\le[X,Y]\le\sqrt{du}$.
Let $H$ project onto $A$. For $j\in U$ use
$V_j=2(P+H) f_j-f_j$, so $|V_j|^2=q_j$ by triangle freedom.
Take $0\le h\le2$ and set
$$
Z_j=V_j-(X+h\psi)/m,\quad
\kappa=\min_{1\le k\le m}\frac{(m-(1+h)k)^2}{mk},\quad
L=2(m+1-h).
$$
For $i\in S$ put $\beta_i=[f_i,Y]-q_i$ and
$e_i=\sum_{j\in T}\max(0,[f_i,f_j])$.
Then $\beta_i\ge-e_i$. If $i$ has $k>0$ actual neighbors in $U$,
the sum of $[Z_j,f_i]$ over them is
$(1-(1+h)k/m)q_i+\beta_i$ since $Pf_j\perp f_i$ there.
Bessel in the rows followed by Cauchy over these neighbors gives
a contribution to $m\sum_{j\in U}|Z_j|^2$ of at least
$$
\kappa q_i+2(m/k-1-h)\beta_i
$$
after dropping the square in $\beta_i$. On the other hand
$\sum_{j\in U}[V_j,X]=[X,Y]+2[PX,PY]$ and
$4[PX,PY]\ge(d+u)^2/9-|X-Y|^2$ by polarization. Therefore
$$
m\sum_{j\in U}|Z_j|^2\le
9h^2+(2h-2)d+(m+1-6h)u-(d+u)^2/9-4\sum_{i\in S}\beta_i.
$$
After combining, the coefficient charged to $\beta_i$ lies in $[0,L]$.
For $k=0$ there is no Bessel contribution and $\beta_i=-q_i$.
Its error is at most $(4+\kappa)e_i\le Le_i$ for all parameters used.
Taking the upper tangent to the negative square at $d+u=9h$ gives
$$
0\le D_m(h):=18h^2-(2+\kappa)d+(m+1-8h)u+LE. \tag{2}
$$
Use also $D_v(h')$ with $(d,u)$ replaced by $(9-u,9-d)$,
since transposition preserves the sum in (1).

The [checker](mixed_low_positive.py) verifies the following rational
comparisons.

* At $m=5$ use $D_5(1)$ in both orders. At $m=4$ use
  $2D_4(3/4)+D_6(4/3)$. Both sums are negative by $d\ge m-1$
  and the stated interval for $u$.
* At $m=2,3$ use
  $(v-1)D_m((m-1)/4)+(m-1)D_v((v-1)/4)$.
  If $d\ge u$, replacing $d$ by $u$ only increases the sum,
  which is negative at both endpoints of the interval for $u$.
  Hence $u>d$. In particular some $z\in A\setminus S$ has an
  actual contact in $U$. Otherwise $[X,Y]=u>\sqrt{du}$.

## Finishing the two small covers

Group $S$ by the exact mask of actual contacts in $U$, now including
the empty mask. Use all $2^m$ groups, then $z$ and the remaining
$9-m$ outside events as one group. In $B$ keep each member of $U$
and the group $T$. Leave $C$ as one unrestricted group.
Use the [grouped projection Gram](MIXED_LOW.md#projection-test-and-verification).
Each mask group has unrestricted cardinality. In particular its
two opposite projections need not be orthogonal. Relabel $U$ so
$z$ sees only its first column or sees at least its first two.
All contacts from the remaining outside events are unspecified.

For each mask group $I$ append one nonnegative variable
$\ell_I=\sum_{i\in I}e_i/9$. In **unscaled** products impose
$$
\Big(\sum_{i\in I} f_i,Y\Big)+\ell_I\ \ge\sum_{i\in I}p_i,
\qquad 10000\sum_I\ell_I\le1
$$
with real parts understood. The last inequality is the contrary
assumption, so the new coordinates have modulus at most one too.
The [four integer certificates](mixed_low_positive.json.gz) give
contradictions by the same residual test as in the grouped proof.
Run `python3 -B -S mixed_low_positive.py` to check the arithmetic
and certificates. Optional regeneration uses `--generate` without `-S`.

## Positive low degrees

If a row of probability $x$ has only one **positive** entry in $B$,
at column $b$, let $y=p_b$, $t$ the mass of all actual neighbors
of $b$ in the row context, and $z=\operatorname{Re} f_i^* f_b\ge x$.
The [four-sector argument](../../exclusions/20-single-neighbour.md)
works with $z$ in place of the contact value. The sectors are the row,
the other actual neighbors of $b$, its neighbors in the third context
and the state remainder. The latter two state components have products
$y,-y$ with $f_b$. Combining the first two sectors gives
$y\ge y^2/t+4y^2/(1-t)$, so $y<t$ and $t>x$ since otherwise
$z=y\ge x=t$. Keeping the sectors separate now gives
$$
y\ge\frac{z^2}{x}+\frac{(y-z)^2}{t-x}+\frac{4y^2}{1-t}
\ge x+\frac{(y-x)^2}{t-x}+\frac{4y^2}{1-t}.
$$
The unconstrained minimum in $z$ is at $xy/t<x$. Nonnegative
discriminant in $y$ therefore gives
$x\le t(1-t)/(1+15t)\le1/25$.

For a row with exactly two positive entries take just these two
columns in the [simplex proof](SIMPLEX.md). More generally take
any set of $k\ge2$ actual contacts with total real overlap $u\ge q$
for a row of probability $q$. The two affected sums in that proof
are $u$ and $r-u$ in place of $q$ and $r-q$. Thus the right side
of the simplex inequality acquires the term
$2\lambda(1+\lambda-g_C)(u-q)$, nonnegative for both displayed
parameter choices there. In particular $q\le2209/23425$ at two
positive entries. A ten has total deficit $\sum_i(1-9p_i)=1$.
A row with one positive entry costs at least $.64$ and one with
two costs more than $.151$. Thus there are at most six such rows,
or at most two doubletons with one singleton. The resulting entry
floors are $2\cdot6+3\cdot4=24$ and $1+2\cdot2+3\cdot7=26$.
