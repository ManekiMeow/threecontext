# A strict upper overlap bound for two tens and any third size

**Theorem.** In any positive three-context GHZ realization with two tens, over either field and in any dimension, let $Q$ be the sum of the six ordered squared Frobenius overlaps of the full contexts. Then
$$
\boxed{18+1/36 < Q < 22-1/75.}
$$
In particular the [spectral endpoint 22](SPECTRUM.md) cannot be attained or approached. This upper bound allows **any** third size. The lower bound is [the earlier result](Q.md). If a degree of at most two occurs between the tens, the interval shrinks further to
$$
18+17/200 < Q < 22-1/25.
$$

## One compression that cannot be small

On the state complement write $A,B$ for the reduced projections of rank nine and $C$ for the remaining reduced projection. We have $\operatorname{Re}\operatorname{tr} ABC=-1$ by triangle freedom. Put $E=A+B+C-3I/2$ and
$$
D=2AEB=A(I+2C)B.
$$
We use $\|D\|_F^2>1/72$. Here is how to read this consequence of [the lower bound proof](Q.md) independently of $Q$. Suppose $\|AEB\|_F^2\le t=1/288$. This also bounds $BEA$. Since $2AEB=2AB+A(2C-I)B$, the operator norm of $AB$ is at most $(1+2\sqrt t)/2$. The [neighbor mass inequality](../../exclusions/105-overlap-range.md) (3) summed in either direction now gives the last bound of (1) in the lower bound proof. Thus all three starting bounds hold. The rest of that proof, through the contradiction after (4), uses these bounds only for the two directions of this same pair. In particular its matrix $K=AEBA+ABEA$ satisfies the required $\|K\|_F\le(1+2\sqrt t)\sqrt t$. This proves the claimed compression bound.

If a low degree occurs between the tens, the same reasoning with [note 105](../../exclusions/105-overlap-range.md) gives $\|D\|_F^2>17/400$. In fact, assuming the reverse would give $\|AEB\|_F^2\le17/1600<4/375$ and $\|K\|_F\le (1+\sqrt{17/400})\sqrt{17/400}/2<1/8$. The low event, witness budget, missing pairs and single-column subtraction all concern just this pair, so the contradiction of that note applies.

## Splitting into principal planes

Choose principal bases $a_i,b_i$ of the two ranges, so $a_i^* b_j=s_i 1_{i=j}$ for $0\le s_i\le1$, $i=1,\ldots,9$. In each plane the eigenvectors $e_+,e_-$ of $A+B$ are the normalized sum and difference, with eigenvalues $1\pm s_i$. At $s_i=1$ supply an unused orthogonal direction for $e_-$, extending all projections by zero if necessary. At zero use the same sum and difference convention. Write $s=s_i$, $p_\pm=\|C e_\pm\|^2$ in this plane. Define
$$
t_i=(s-1/2)^2+s(1+s)p_+ +s(1-s)(1-p_-),\quad
W_i=(1-s^2)(p_++p_--1),\quad
\eta_i=4t_i-W_i .
$$
Indeed $t_i=1/4+2s\operatorname{Re}(a_i^*Cb_i)$, so $\sum t_i=1/4$. Also
$$
\sum W_i=\operatorname{tr}(C(A+B))-2\operatorname{Re}\operatorname{tr} ABC-9+\operatorname{tr}(AB)=Q/2-10.
$$
Here $Q/2$ includes three state contributions. Consequently $\eta=\sum\eta_i=11-Q/2$. Every summand is nonnegative. At $(p_+,p_-)=(0,0),(0,1),(1,0),(1,1)$ its values are
$$
2-s^2,\quad(2s-1)^2,\quad(2s+1)^2,\quad9s^2.
$$
These suffice by affinity on the unit square.

## Near the endpoint

Suppose $\eta\le1/150$. Let $l=\min_i s_i$. If $l>0$, then $l<1$ by the budget on the $t_i$, and
$$
\frac{l}{1-l}(1-\eta)
\le\sum_i s_i(1+s_i)p_{+,i}
\le\tfrac14-(l-1/2)^2=l(1-l).
$$
The first inequality uses $W_i\le(1-s_i^2)p_{+,i}$. Hence $1-\eta\le(1-l)^2$ and $l\le\eta$. The conclusion $l\le\eta$ also holds if $l=0$. All other cosines satisfy $(s_i-1/2)^2\le l(1-l)$ and therefore $s_i\ge2/5$.

For a principal pair define
$$
d_i=\tfrac12\left(\|D b_i\|^2+\|D^*a_i\|^2\right),\qquad
\sum_i d_i=\|D\|_F^2.
$$
Since $Db_i=2s a_i-A(I-2C)b_i$, expanding and using the contraction on the last term gives $\|Db_i\|^2\le4t_i$. The same holds for $D^*a_i$. For $s\ge2/5$ the corner values above give $9s^2 p_+\le\eta_i$ since $(2s+1)^2\ge9s^2$. Thus
$$
d_i\le\eta_i+W_i\le\left(1+\frac{1-s^2}{9s^2}\right)\eta_i\le\frac{19}{12}\eta_i.
$$

On the exceptional plane $s=l$, put $v_\pm=1-p_\pm$. Expand instead $Db_i=3s a_i-2A(I-C)b_i$, and likewise for $D^*a_i$. In the quadratic terms drop the outer projections and average, using
$$
\|(I-C)a_i\|^2+\|(I-C)b_i\|^2=(1+s)v_++(1-s)v_-,\qquad
2\operatorname{Re}(a_i^*(I-C)b_i)=(1+s)v_+-(1-s)v_-.
$$
This gives
$$
\begin{aligned}
d_i &\le 9s^2+(2-6s)(1+s)v_+ +(2+6s)(1-s)v_-,\\
\eta_i &= 9s^2+(1-5s)(1+s)v_+ +(1+5s)(1-s)v_- .
\end{aligned}
$$
Since $s\le1/150$, the two coefficient ratios are at most $2/(1-5s)\le60/29<25/12$ and $2$, respectively. Summing both estimates gives
$$
\|D\|_F^2\le (25/12)\eta\le 1/72,
$$
the desired contradiction.

With a low degree between the tens, suppose instead $\eta\le1/50$. Then $2l-l^2\le\eta$ gives $l\le1/90$, and all remaining cosines exceed $1/3$. The large-plane coefficient is at most $17/9$. On the small plane the first ratio is $2+4s/(1-5s)\le2+4/85<25/12$, the second at most two. This gives $\|D\|_F^2\le1/24<17/400$, again impossible.

## A linear inequality throughout the interval

The two estimates on $d_i$ can be combined without assuming $\eta$ small. Write $z=v_++v_-$. Subtracting $\eta_i$ from each gives
$$
d_i-\eta_i\le(1-s^2)\min(z,1-z).
$$
For $z\in[0,1]$ we have $\eta_i\ge (1-z)9s^2+z(2s-1)^2$, by expanding about the corner $(1,1)$ and using the smaller coefficient. This is at least $\min(z,1-z)(13s^2-4s+1)$. For $z>1$ the desired estimate already follows by nonnegativity of $\eta_i$. Since $1-s^2\le(17/12)(13s^2-4s+1)$ by $233s^2-68s+5>0$, summation yields the usable linear constraint
$$
12\big(\operatorname{tr}(AB)-4+4\operatorname{tr}(ACBC)\big)
=12\|D\|_F^2\le29(11-Q/2).
$$

## A related fourth-moment inequality

The same principal planes give
$$
2\operatorname{tr}(ABAB)+\operatorname{tr}(C(A+B))\le7.
$$
Indeed $(s^2-1/4)^2+W_i/2\le(9/4)t_i$. At the corner $(1,1)$ the slack is $s^2(11/2-s^2)$. At the other three corners $W_i\le0$ and $(s+1/2)^2\le9/4$. Sum and substitute for $\sum W_i$. Both traces here use the reduced projections.
