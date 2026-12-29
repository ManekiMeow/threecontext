# Disjoint neighborhoods strengthen the upper principal cosine bound

**Theorem.** For two positive ten-event contexts in a three-context
GHZ realization, the largest principal cosine off the state satisfies
$$
\boxed{s<4999/5000.}
$$
This strengthens the [first bound](TT_PRINCIPAL_TOP.md) by a factor
of six in $1-s$. The third context has arbitrary size. All dimensions,
positive probabilities and both fields are allowed. Use actual nonzero
overlaps throughout.

The main additional point is that if one singular value off the state
is close to one, **all the others are close to one half**. Disjoint
neighborhoods then require large components in the first singular vector.
This contradicts the small total deficit outside a degree-four row.

## 1. Two norm estimates

Use the notation and identities of [the first bound](TT_PRINCIPAL_TOP.md).
In particular $A,B$ are the isometries of the two tens, $C$ the third
projection, $u=\sqrt p$, $v=\sqrt q$, $T=A^*B$ and
$S=2(P_A+P_B+C)-3I-3\psi\psi^*$. Put
$\delta_i=\|SA_i\|^2=1-9p_i$ and $\epsilon_j=\|SB_j\|^2=1-9q_j$.
They sum to one on each side.

Suppose $e=1-s\le e_0=1/5000$ and put $t=.0283>2\sqrt{e_0}$.
Choose a unit principal pair $a\perp u,b\perp v$ with $Tb=sa,T^*a=sb$.
The two Frobenius estimates there give
$$
\|SA-Bb\,a^*\|_F^2,\quad \|SB-Aa\,b^*\|_F^2\le4e .
$$
For each remaining singular pair $a',b'$ off the state of cosine $s'$,
$$
\|SBb'\|=\|2s'Aa'+(2C-I)Bb'\|\ge |2s'-1|.
$$
Thus $\sum_{s'}(2s'-1)^2\le4e$ by applying the second Frobenius
estimate on $b^\perp$. In particular
$$
F=4T^*T-I-3vv^*-(4s^2-1)bb^*,\qquad
\|F\|_F\le t(2+t)<.041\sqrt 2 . \tag{1}
$$
Indeed $F$ vanishes on $v,b$ and has remaining eigenvalues
$(2s'-1)(2s'+1)$ with $2s'+1\le2+t$.

## 2. A degree-four row captures the opposite deficit

Fix $i$ in $A$, using its neighborhood $N$ in $B$, degree $d=|N|$,
$L=\sum_{j\notin N}\epsilon_j$, $\gamma=\|b_{N^c}\|^2$ and
$\alpha=|a_i|^2$. Subscripts on coefficient vectors set the remaining
coordinates to zero. Write $Q=\|P_B A_i\|^2$, $p=p_i$ locally,
$R=SA_i-\overline{a_i}Bb$, $E=\|R\|^2$.
The Frobenius bounds imply
$$
|\sqrt\gamma-\sqrt L|\le t,\qquad
|\sqrt\alpha-\sqrt{\delta_i}|\le\sqrt E.
$$
The exact defect identity (1) of the first bound, with $P_N$ the
projection onto the listed $B$ columns, reads
$$
p(d-4+L)=\|P_N SA_i\|^2-\operatorname{Re}(SA_i)^*P_B A_i .
$$
Substituting $SA_i=\overline{a_i}Bb+R$ gives
$$
p(d-4+L)+(\gamma-e)\alpha
=\|P_N R\|^2+
\operatorname{Re} R^*(2\overline{a_i}B b_N-P_B A_i). \tag{2}
$$

There is no $d\ge5$. Indeed the vector multiplying $R$ has squared
norm $Q+4(e-\gamma)\alpha\le1+4e$, so
$$
p(d-4+L)+\gamma\alpha\le 5e_0+t\sqrt{1+4e_0}<.03.
$$
Since $p>1/50$ by the [probability floor](TT_HIGH_FLOOR.md),
this leaves only $d=5,p<.03$. The five missed events have
$L>.15^2$ by the [parity trace estimate](TT_PRINCIPAL_TOP.md).
Specifically, split them by degree parity into groups of $m,5-m$.
Then $4+\sqrt{1-L}$ is bounded by the sum of the two trace caps there.
It follows that
$$
p+\gamma\alpha>1/50+(.15-t)^2(.85-t)^2>.03
$$
as $\sqrt{1-9p}>.85$. The argument applies on both sides.

Call degree four high. For such a row $Q\le1-6p$ by the nonnegative
defect in the first bound. We can remove the state component of
$2\overline{a_i}B b_N-P_B A_i$ because $R\perp\psi$. The squared
norm left over is
$$
Q+4(e-\gamma)\alpha-
|2\overline{a_i} v^* b_N-\sqrt p|^2.
$$
On contacts $A_i^*SB_j=T_{ij}-3\sqrt p\,v_j$. Multiplying by
$(b_N)_j$ and summing gives
$$
3\sqrt p\,v^*b_N=(\gamma-e)a_i-R^*B b_N.
$$
Consequently the squared norm left over is at most
$$
1-7p-\tfrac83(\gamma-e)\alpha+\tfrac43\sqrt{E\alpha}.
$$

The following three bounds will suffice. Each assumes $E\le4e_0/K$.
The column $U$ bounds $\sqrt E$ above.

| $K$ | $U$ | Conclusion $L<l$ |
|---:|---:|---:|
| 1 | .0283 | .130 |
| 2 | .0200 | .090 |
| 4 | .0142 | .064 |

To verify a row assume $L\ge l$, put $r=\sqrt{\delta_i}$ and
$g=(\sqrt l-t)^2-e_0>0$. We have $\gamma-e\ge g$ and
$[r-U]_+\le\sqrt\alpha\le r+U$. The norm multiplying $\sqrt E$
in (2) is bounded by
$$
\sqrt{(2+7r^2)/9+4U(r+U)/3}
\le .473+.83r^2+1.42Ur
$$
by squaring. Equation (2) now implies
$$
0\ge c-Jr^2-1.42U^2r+g[r-U]_+^2,\quad
c=l/9-U^2-.473U,\qquad J=l/9+.83U.
$$
The right hand side decreases up to $U$ and $g>J$.
Its minimum is
$c+gU^2-(2gU+1.42U^2)^2/(4(g-J))>.00005$
in each row, a contradiction.

## 3. What a missed triple must see

By [Theorem 3.22e](../../exclusions/96-subcubic-independent.md)
some row is high. Label the side with more high rows $A$, breaking
ties arbitrarily, and let $k$ be their number. Each captures more
than $.87$ opposite deficit. Summing these captures counts each
opposite deficit at most four times, so $1\le k\le4$. Choose a high
row $x$ with smallest $E$. Use $N=N_x,L=L_x$ in what follows.
Then $E_x\le4e_0/k$, so $L<.13$, even $L<.09$ for $k\ge2$ or
$L<.064$ for $k=4$.

Two $B$ events are called disjoint when their lists in $A$ do not
meet. If $j$ is disjoint from all $l\in H$ for a nonempty set $H$,
put $M=\|v_H\|^2,z=v_H/\sqrt M$ and $f_j=|(Fz)_j|$.
Since $(T^*Tz)_j=0$, (1) yields
$$
\sqrt{q_j M}\le |b_j|\,|b^*z|+f_j/3,\qquad f_j<.041. \tag{3}
$$
Here $f_j\le\|F_{j,H}\|_2\le\|F\|_F/\sqrt2$ by Hermitian symmetry.

* All six missed events in $N^c$ pairwise meet. Otherwise apply (3)
  with $H$ a singleton. The left side is at least $\sqrt{.87}/9$,
  while the right side is at most $(\sqrt{.13}+t)^2/2+.041/3$,
  strictly less.
* Every event missed by any high row has degree three or four.
  Indeed degrees one or two would give deficit above $.13$ by the
  [singleton estimate](../../exclusions/96-subcubic-independent.md)
  or [degree-two estimate](SIMPLEX.md).
* A degree-three $B$ event $j$ with $\epsilon_j<.13$ incident to a
  high row has at least two disjoint $B$ events. If $c\ge1$ of its three neighbors are high,
  its lists of other contacts through the three neighbors have total
  size $6+c$ or less. Any two high neighbors share more than $.74$
  deficit in $B$. Since $\epsilon_j<.13$, each subsequent high
  neighbor repeats at least one contact besides $j$ from the first
  high neighbor. Hence the number of distinct other contacts is at
  most $6+c-(c-1)=7$.
* For $k\ge2$, a degree-three event cannot be incident to exactly one
  of $x$ and another high row $y$. Otherwise it has $\epsilon_j<.13$
  and the preceding count applies. Take two events disjoint from $j$ as
  $H$ in (3). They are both missed by the high row incident
  to $j$. Since $j$ is missed by the other high row, (3) would give
  $$
  \frac{\sqrt{.87\cdot1.87}}9
  \le (\sqrt{.13}+t)(\sqrt{.09}+t)+.041/3 ,
  $$
  which is false. Here the two factors bound $|b_j|,\|b_H\|$ in
  some order by the two missed-set bounds.

Let $J$ be the degree-three events missed by $x$ and $n=|J|$.
For $k=1$ we have $n\ge5$. For $k\ge2$ at least one neighbor of
$x$ must itself be high. Indeed any other high row $y$ has a
different list. Identical lists would allow merging two events by
adding their weighted vectors, giving a nine facing a ten, as in
[the cubic exclusion](../../exclusions/95-cubic-analytic.md).
Thus an event in $N_x\setminus N_y$ exists and must be high by the
last bullet and the small-degree bounds. Hence $n\ge7-k$.

Finally each $j\in J$ has no high neighbor, by choice of $x$ for
$k=1$ and the last bullet otherwise. Its three neighbors give at
most six other contacts, leaving at least three disjoint events.
All these disjoint events belong to $N$ by the first bullet.

## 4. Summing the disjoint constraints

For each $j\in J$ choose three events $H_j\subseteq N$ disjoint from $j$.
Their mass is at least $(2+L)/9$ since the entire deficit in $N$
is $1-L$. For any $w\le(2+L)/9$ with $w\ge0$, (3) gives
$$
\sqrt{q_j w}\le |b_j|\sqrt{1-w}+f_j/3.
$$
Indeed $b\perp v$ and $v^*z=\sqrt M$. Moreover the errors satisfy
$\sum_{j\in J}f_j^2\le\|F_{J,N}\|_F^2<.041^2$
by (1) and $J\cap N=\varnothing$. Taking Euclidean norms and using
$\|b_J\|\le\sqrt L+t$ proves
$$
\sqrt{(n-L)w/9}\le(\sqrt L+t)\sqrt{1-w}+.041/3. \tag{4}
$$
In each row of the table take $w=(2+L_{\min})/9$ and replace $n,L$
in (4) by $n_{\min},L_{\max}$, respectively. In all four cases the
left side still exceeds the right by more than $.002$.

| $k$ | $n_{\min}$ | $L_{\min}$ | $L_{\max}$ |
|---:|---:|---:|---:|
| 1 | 5 | 0 | .110 |
| 1 | 5 | .110 | .130 |
| 2 or 3 | 4 | 0 | .090 |
| 4 | 3 | 0 | .064 |

This proves the claim. Decimal constants are rational. Run
**python3 -B -S tt_principal_sharp.py** for the [exact comparisons](tt_principal_sharp.py).
