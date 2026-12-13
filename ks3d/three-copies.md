# Two chains must cross three copies

**Theorem 94.1.** Keep the two survivor pairs of §92. Unless
all three splits belong to the same survivor, at least one
outer endpoint has a conflict back to itself using only pole
pairs of $J$. One survivor must have $\sec d>3/2$, and
with only two splits the stronger $\sec d>13/7$ holds.

## A bound for every interval in the component

In fact $c=\cos d>1/3$ for either survivor. Otherwise fix its
middle member as in [§92](one-per-path.md). There are at most
four interior cuts in the two copies, even after inserting
the middle line, since each different line other than that
one costs three and $E\le10$. Thus both the pinned ratio
and $c^2T$ are bounded by
$$
 Q=\frac{\cos^6(d/3)}{1-c^2}.
$$
Here the other intervals cost at most the squared secant of
their total length, at most $1/(1-c^2)$. Since $d>6/5$,
$Q\le(9/8)\cos^6(2/5)<7/9\le1-2c^2$. This contradicts
the argument for (2) of §92.

## The combined crossings

Suppose no endpoint conflicts with itself through pole pairs
of $J$. As in [§93](distinct-splits.md) all four cross
choices then require chains. For $k=i,j$ put $c_k=\cos d_k$
and use $F_k,G_k$ as in §93, allowing arbitrary splits.
Crossing a full copy costs a cosine factor $c_k F_k$ or
$c_k G_k$. Both are at most one.

Start at $L_i$ pointing at zero. Use $p$ as in §93.
We can choose two chains using each endpoint once which
together traverse at least **three** copies of each survivor
interval, including one of each kind.

* For $j=i+1$ use $L_i,L_j$ and $R_i,R_j$. From zero to
  $\pi/2+p$ either arc includes both types of $i$ copy and
  at least one $j$ copy. Indeed the increasing arc includes
  the copies of $i$ starting at $0,\pi/2$, the decreasing
  one those at $\pi,3\pi/2$. The other chain exchanges the
  roles by reflection, reversing slot order and swapping
  $L,R$.
* For $j=i+2$ use $R_i,L_j$ and $L_i,R_j$. Either arc
  from $\pi+d_i$ to $p$ contains both kinds for both
  survivors, including the middle copies starting at
  $\pi/2,\pi/2+p$ or $3\pi/2,3\pi/2+p$. Either arc from
  zero to $\pi+p+d_j$ contains at least one further copy
  of each, since $p+d_j\le\pi/2$.

These traversals are counted with multiplicity between the
chains. Their endpoint products multiply to $c_i c_j$, so
$$
 1\le\prod_{k=i,j} c_k^2 F_k G_k\max(F_k,G_k).
$$
If only one copy of $k$ is split, even many times, its
contribution here is strictly below one since its factor is
strictly below $1/c_k$. The unsplit case is immediate. With
one split on each copy, the contribution is at most
$$
 c_k^2\left(\frac{1+c_k}{2c_k}\right)^3
 =\frac{(1+c_k)^3}{8c_k}<1
$$
since $1/3<c_k<1$. This proves the required self-conflict.

## The size of the split interval

Such a conflict gives $T>100/49$ by §§77 and 91.
Each cut increases the product by a factor at most
$(1+\sec d_k)/2$, even when subdividing a piece of an
already split interval. With three cuts the maximum factor
must exceed $5/4$ since $(5/4)^3<100/49$. With two it
must exceed $10/7$. This gives the stated bounds.
