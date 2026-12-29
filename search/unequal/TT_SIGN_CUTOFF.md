# A larger determinant floor from nine-row Grams and weighted trace norms

**Theorem.** For any binary support $H$ between two positive tens in
a three-context GHZ realization, put $\Sigma=J-2H$. With the same
extension freedom as in [the sign-rank theorem](TT_SIGN_RANK.md),
$$
\boxed{y=|\det\Sigma|/512\ge21.}
$$
In particular $|\det H|\ge7$ and $|\det(J-H)|\ge28$, since the latter
magnitude exceeds the former by $y$ and is at most four times as
large. This holds for arbitrary third size and ambient dimension over
either field, with no degree restrictions.

The same conclusion holds for all choices in the
[positive real overlap theorem](TT_POSITIVE.md). Its proof gives the
same lower bound on $y$ used to start the argument here and the same
trace norm inequality. The deficit bound is independent of the choices.
For fractional choices the determinant bounds then follow by interpolation
with the fixed signs proved there.

We combine a fourth moment test with exact trace norm witnesses for
the exceptional sign Grams. The sign rows do not have to be identified
with physical edges when checking those witnesses. Run
**python3 -B -S tt_sign_cutoff.py** for the [standard-library checks](tt_sign_cutoff.py).
Decimal constants are rational.

## Either the determinant is large or one deletion is exceptional

Assume $10\le y\le20$, using [the previous determinant bound](TT_SIGN_VOLUME.md).
Let $\delta_i=1-9p_i$ and $\epsilon_j=1-9q_j$ be the two deficit
lists, each summing to one. Write $e(\epsilon)=\sum_j\epsilon_j^2$,
and similarly for $\delta$. Set $W=\operatorname{diag}(1-\delta_i)$,
$V=\operatorname{diag}(1-\epsilon_j)$. Use
$$
Z=W^{1/2}\Sigma V^{1/2}/3,\quad
z_i=\sigma_i(Z),\quad u=\min_i z_i,\quad \chi=\sum_i z_i^4 .
$$
The [reflection argument](TT_SIGN_RANK.md) gives
$\sum z_i^2=9$ and $\sum z_i\ge9$.

We first show $u<.0717$. Put a prime on a sum or product to omit $u$.
Then $\sum'(z_i-1)^2\le2u-u^2$. If $.0717\le u\le .08$, all other
$z_i\ge.60$ and $\log z_i\ge z_i-1-.7(z_i-1)^2$. If $.08\le u\le.09$,
use $z_i\ge.58$ and coefficient $.75$ instead. For each coefficient $c$
this gives
$$
\prod z_i\ \ge\ u\exp(-u-c(2u-u^2))>20\cdot512\cdot3^{10}/10^{10}.
$$
The expression increases over each indicated interval, and
$e^{-r}\ge1-r+r^2/2-r^3/6$ at the lower endpoints. For $u\ge.09$,
use $\log z\ge z-1-2(z-1)^2$ for all ten values. Then
$\prod z_i\ge e^{-5/2}>1/16$, again sufficient. The three log lower
bounds follow by differentiation, with the minimum slack at one or
the left endpoint. At the endpoint the first six terms of the positive
exponential series suffice. These product bounds contradict $y\le20$
by AM–GM on $\det W,\det V$.

For $u\le.0717$, every other $z_i\le M=1.3419$ by
$z_i^2+(9-u-z_i)^2/8\le9-u^2$.
Put $b=.95$ and expand
$(z-b)^2(z-M)(z+2b+M)\le0$ on $[0,M]$. This gives
$$
z^4\le a z^2-d z+c,\quad
a=3b^2+2bM+M^2,\quad d=2b(b+M)^2,\quad c=b^2 M(M+2b).
$$
Hence
$$
\chi\le u^4+a(9-u^2)-d(9-u)+9c<8+16\cdot8.68/81
$$
by evaluating the increasing polynomial at $.0717$.

Choose the orientation with $e(\delta)\ge e(\epsilon)$. For the
row-deleted sign matrix $S_i$ of size nine by ten let
$D_i=(81/16)\|S_i V S_i^\top/9-I\|_F^2$.
The [weighted fourth moment](TT_SIGN_VOLUME.md#a-weighted-fourth-moment)
gives
$$
\chi\ge 8+e(\delta)+\tfrac{16}{81}\sum_i\delta_i D_i.
$$
Thus **some** deletion satisfies $D_i+(81/16)e(\epsilon)<8.68$.

## Which nine-row Grams are needed?

Switch column signs in this deletion to make each negative count even.
Use the [nine-row Gram notation](TT_HIGH_MINOR.md). The column Gram
$B$ has diagonal nine, off-diagonals $1,-3,5,-7,9$ and pair weights
$k_{jl}=(B_{jl}^2-1)/8$. Use the actual total weight $K\ge8$, weighted
degrees $d_j$, $D=\max d_j$, $m=\sum d_j\epsilon_j$ and
$c_0=K-D\ge3$. We need
$$
K-\tfrac12-m+\tfrac{161}{16}e(\epsilon)+\sum_{j<l}k_{jl}\epsilon_j\epsilon_l
<8.68. \tag{1}
$$
A lower bound for its left side, for any scalar $r$, is
$$
K-\tfrac12-r-\frac{4}{161}\sum_j(d_j-r)_+^2 .
$$
This drops the nonnegative last sum and completes squares.

If $c_0\ge7$ and $K\ge18$, set $r=K-10.5$. At most four positive
parts occur since $2K/(K-10)<5$, and each is at most $3.5$. This
contradicts (1). For $11\le K\le17$ use $D\le D_0=K-7$ in the
[two Cauchy bounds](TT_SIGN_VOLUME.md#deletion-bounds).
The left side of (1) is at least
$$
K-\tfrac12-m+\frac{m^2}{2K}+
\left(\tfrac{161}{16}-\tfrac{D_0}2\right)
\left(\tfrac1{10}+\frac{(m-K/5)^2}{2KD_0-2K^2/5}\right).
$$
Each quadratic has minimum above $8.68$.

For $3\le c_0\le6$ use the same generator as the
[strict minor proof](TT_HIGH_STRICT.md), including the two-triangle
singular deletion. Replace the old variance threshold by (1), dropping
a Gram only when an explicit scalar $r$ proves the bound. Here $B$
has rank nine because the full sign matrix is invertible.
For $c_0\ge7$ we have only the following possibilities left.

* $K=8$ is impossible since all degrees would be at most one.
* $K=9$ has all degrees at most two and is covered by the same
  two-cycle and path calculation as in the strict minor proof.
* $K=10$ has all degrees at most three. If removing some degree-three
  column leaves independent columns, the remaining Gram has weight
  seven. Use the same generator with maximum degree three, extending
  by exactly three units of weight.
* Otherwise a null vector $z$ of $B$ vanishes on the degree-three
  vertices. The only possible weights are one and three on nonzero
  edges. Weight-three endpoints have degree three. Hence
  $$
  0=z^\top Bz=(\sum z_j)^2+4\sum(2-d_j)z_j^2+
  4\sum_{k_{jl}=1,\ j<l}(z_j-z_l)^2 .
  $$
  Each term is nonnegative. Nonzero entries can occur only on isolated
  cycles of degree-two vertices and are constant there. At least two
  cycles are needed. Take their lengths $3\le a\le b$, $a+b\le10$,
  and allow every assignment of weights zero, one or three of total
  $10-a-b$ among the at most four remaining vertices. Deleting the
  first cycle vertex leaves an invertible Gram.

## Completion and trace norm test

Write the nine-row sign matrix as $[A,v]$, with $G=A^\top A$
invertible and $h=A^\top v$. Put $B=[A,v]^\top[A,v]$.
For the missing sign row $z$ fix the first entry positive by a row
flip. The determinant magnitude after adjoining it is
$$
\sqrt{\det G}\,\left|z\cdot(G^{-1}h,-1)\right|.
$$
Test all 512 sign choices in this formula. Keep the requested
determinant interval. The corresponding ten-column Gram is
$P=B+z^\top z$. Repeated Grams may be dropped after simultaneous
signed permutations. This is safe because the necessary condition
$\|W^{1/2}\Sigma V^{1/2}\|_*\ge27$ is invariant under such changes
with the weights correspondingly permuted.

Every possible row $r$ up to sign must satisfy $rP^{-1}r^\top=1$.
Indeed $\Sigma P^{-1}\Sigma^\top=I$. Obtain the set of possible rows
by this test on the 512 choices with first sign positive. At least ten
distinct rows are needed since $\Sigma$ is invertible.

For any positive definite $L$, completing squares against a contraction
gives
$$
54\le2\|W^{1/2}\Sigma V^{1/2}\|_*
\le\operatorname{tr}(VL)+\operatorname{tr}(W\Sigma L^{-1}\Sigma^\top).
$$
Let $a,b$ be the two smallest diagonal entries of $L$, and $c,e$
the two smallest values of $rL^{-1}r^\top$ on the possible rows.
By the [probability floor](TT_HIGH_STRICT.md) every deficit is at most
$.7569$. The last upper bound is therefore at most
$$
\operatorname{tr}L+\operatorname{tr}(PL^{-1})-
.7569(a+c)-.2431(b+e).
$$
The checker obtains a strict upper bound below $54$ for every remaining
case. It starts with five rounded Newton iterations for $\sqrt P$
and can adjust the trial matrix using the minimizing indices. Only
the final rational matrix is relevant. The exact test verifies positive
definiteness by elimination, computes the inverse and checks the
displayed inequality with denominators cleared.

The checks retain 15,664 ten-column Grams after the indicated
reductions. Of these, 107 have fewer than ten possible rows and 15,384
pass the initial dual test. The last 163 and 10 pass after one and two
matrix adjustments, respectively.
