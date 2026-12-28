# A polar decomposition bound on the total overlap of two tens and a third context

**Theorem.** For two positive ten-event contexts and a third of any
size in a three-context GHZ realization, write $Q$ for the sum of
the six ordered squared Frobenius overlaps of the full contexts.
In every dimension and over either field,
$$
\boxed{Q<22-\frac1{\sqrt{18}}.}
$$
If either direction between the tens has a degree of at most two,
$$
\boxed{Q<22-\frac{\sqrt{17}}{10}.}
$$

The result follows from a stronger inequality near the upper endpoint.
On the state complement write $A,B$ for isometries of the two reduced
tens and $C$ for the reduced third projection. Use the matrices
$$
T=A^*B,\qquad F=A^*(2C-I)B,\qquad D=A^*(I+2C)B,\qquad
\eta=11-Q/2,\qquad d=\|D\|_F .
$$
We will prove
$$
\boxed{\eta\le .21\quad\Longrightarrow\quad
d\le\sigma_{\min}(F)\le\eta.} \tag{1}
$$
Here and below decimals are exact. The
[compression bounds](Q_UPPER.md#one-compression-that-cannot-be-small)
give $d>1/\sqrt{72}$ in general and $d>\sqrt{17}/20$ in the low-degree
case. Both constants are less than $.21$, so (1) proves the theorem.
The argument uses no rank constraint on $C$.

## A distinguished diagonal entry

The contraction $F$ has $\operatorname{tr}(I-F^*F)=1-d^2$ by the
[transfer identity](TT_TRANSFER.md#a-trace-budget-with-a-matrix-identity).
Thus $\sigma_{\min}(F)\ge d$. We need an upper bound as well.
In any two orthonormal bases, distinguish one row and column numbered
zero. Then
$$
\sigma_{\min}(F)\le |F_{00}|+\sum_{j=1}^8(1+\operatorname{Re}F_{jj}). \tag{2}
$$

To see this, write $F=cU+R$ with $U$ its unitary polar factor,
$c=(1+\sigma)/2$ for $\sigma=\sigma_{\min}(F)$ and
$\|R\|_{\rm op}\le(1-\sigma)/2$. Delete row and column zero to obtain
the submatrices $F',U'$. The smallest singular value of $U'$ is
$|U_{00}|$, since $I-(U')^*U'$ is the outer product of the deleted
row restricted to its last eight entries. Therefore
$$
\sigma_{\min}(F')\le c|U_{00}|+(1-\sigma)/2\le |F_{00}|+1-\sigma.
$$
Now $-\operatorname{Re}\operatorname{tr}F'\le7+\sigma_{\min}(F')$
by summing its singular values. This proves (2).

## Principal planes

Choose principal bases of $A,B$, so $T$ is diagonal. As in the
[principal-plane calculation](Q_UPPER.md#splitting-into-principal-planes),
in a plane with cosine $r$ use the unit sum and difference directions
$e_\pm$ with $p_\pm=\|Ce_\pm\|^2$. The actual principal vectors are
$\sqrt{(1+r)/2}\,e_+\pm\sqrt{(1-r)/2}\,e_-$. Set
$$
t_j=(r-1/2)^2+r(1+r)p_+ + r(1-r)(1-p_-),\quad
W_j=(1-r^2)(p_++p_--1),\quad \eta_j=4t_j-W_j.
$$
Here $t_j,\eta_j\ge0$, $\sum t_j=1/4$, $\sum W_j=1-\eta$ and
$\sum\eta_j=\eta$. The diagonal term of (2) is
$$
P_j=1+\operatorname{Re}F_{jj}=(1+r)p_++(1-r)(1-p_-).
$$
In particular
$$
t_j=(r-1/2)^2+rP_j,\qquad
\eta_j=(2r-1)^2+(5r-1)(1+r)p_++(5r+1)(1-r)(1-p_-). \tag{3}
$$

Assume $\eta\le .21$ and distinguish the smallest cosine $s$ at
index zero. We have $s<.12$. Indeed, $s<1$ by the budget on the $t_j$.
For $s>0$ the sum of $r(1+r)p_+$ over all planes is at least
$s(1-\eta)/(1-s)$ by the formula for $W_j$, and at most
$1/4-(s-1/2)^2$. Thus $(1-s)^2\ge1-\eta\ge.79$.

## The exceptional plane and the other eight

In plane zero set
$$
x=(1+s)(1-p_+),\quad y=(1-s)(1-p_-),\quad m=x+y,\quad h=x-y.
$$
Expanding the definitions gives
$$
\eta_0=m-5sh+9s^2,\qquad
\sum_{j=1}^8 t_j=s(h-2s). \tag{4}
$$
In particular $h\ge2s$ by the
[positive lower cosine bound](TT_PRINCIPAL_FLOOR.md), and $m\ge h$.
Also $m<.26$, since otherwise
$\eta_0\ge(1-5s)m+9s^2\ge .26-1.3s+9s^2>.21$.
Consequently
$$
h-2s\le m-2s\le .21+(5m-2)s-9s^2\le .21.
$$

Every other plane has $t_j\le s(m-2s)\le m^2/8<.009$,
and hence $r>.4$. We claim $\eta_j\ge P_j+t_j/2$ on these planes.
By (3) the difference is at least
$$
(7/2)(r-1/2)^2+(4.5r-2)P_j .
$$
For $r\ge4/9$ this is nonnegative. For $.4<r<4/9$, use
$P_j\le .009/.4$ and $1/2-r>1/18$ to obtain the same conclusion.

In the exceptional entry $\operatorname{Re}F_{00}=s-h$.
The imaginary part comes only from the product between
$(I-C)e_+$ and $(I-C)e_-$ and has magnitude at most $2\sqrt{xy}$
by Cauchy. It follows that
$$
|F_{00}|\le\sqrt{m^2-2sh+s^2}\le m-\frac{sh-s^2/2}{m}.
$$
Combining this with (2) and (4) gives
$$
\begin{aligned}
\eta-\sigma_{\min}(F)
&\ge \eta_0-|F_{00}|+s(h-2s)/2\\
&\ge \frac{s}{m}\left[(1-4.5m)(h-2s)+(1.5-m)s\right].
\end{aligned}
$$
The bracket is positive. Indeed $m\le .21+5sm$ gives
$1-4.5m\ge-22.5sm$. Thus the bracket is at least
$$
s(1.5-.26-22.5\cdot .26\cdot .21)>0.
$$
This proves (1).

## Pairing near the endpoint

Equation (4) also quantifies what a near-extremal $Q$ would require
on **all three pairs**. For $\eta\le .21$, each of the two mixed
overlaps with the third context has eight cosines close to $1/2$
and one near one, in the following joint sense. On the direct sum of
the eight ordinary planes define the reference projection $C_0$ onto
their eight difference directions, and take it to be the identity on
the exceptional plane. On the remaining orthogonal complement set it
to zero. Define
$$
L=\sum_{j=1}^8 \frac{t_j}{r_j}\le 2.5s(h-2s).
$$
Then the squared Frobenius errors on the two tens obey
$$
\|(C-C_0)A\|_F^2+\|(C-C_0)B\|_F^2
= m+\sum_{j=1}^8 P_j\le m+L.
$$
Indeed adding the two squared errors cancels the mixed products on
each principal plane. By the singular-value perturbation inequality,
the two mixed lists, in decreasing order, therefore have total squared
distance at most $m+L$ from two copies of the reference list
$$
1,\quad \sqrt{(1-r_j)/2}\quad(1\le j\le8),
$$
sorted in the same way. The TT cosines themselves satisfy
$\sum_{j=1}^8(r_j-1/2)^2\le s(h-2s)$.
