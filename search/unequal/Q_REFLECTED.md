# The reflected principal planes control both sides of the overlap budget

**Theorem.** In any positive three-context GHZ realization with two tens,
let $Q$ sum the six ordered squared Frobenius overlaps of the full
contexts. Work off the state, over either field. Write $A,B$ for the
two reduced ten-event isometries, $C$ for the reduced third projection,
$P_A=AA^*$ and $P_B=BB^*$. Put
$$
R=2C-I,\qquad F=A^*RB,\qquad D=A^*(I+2C)B,\qquad d=\|D\|_F .
$$
For any third size and any ambient dimension,
$$
\boxed{18+2d^2\le Q\le22-2d.} \tag{1}
$$
This strengthens the upper bound in [the principal-plane argument](Q_UPPER.md)
and extends $\eta\ge d$ from [the polar argument](Q_POLAR.md) to the
entire range $\eta=11-Q/2$. In particular the bounds
$Q<22-1/\sqrt{18}$ generally and $Q<22-\sqrt{17}/10$ at a TT
degree of at most two also follow directly, by the
[compression bounds](Q_UPPER.md#one-compression-that-cannot-be-small).

The term
$$
d^2=\operatorname{tr}(P_AP_B)-4+4\operatorname{tr}(P_A C P_B C)
$$
is linear in the usual projection traces. For any available constant
$d_0\le d$ with $d_0\ge0$, (1) gives the linear inequality
$$
\boxed{(1+d_0)(11-Q/2)\ \ge\ d^2+d_0.} \tag{2}
$$
Indeed $d\le1$ and $(1-d)(d-d_0)\ge0$. Possible rational choices are
$d_0=117/1000$ in general or $d_0=206/1000$ at a low TT degree.

## Exact complementary identities

Set $X=I-C$, $P=R P_B R$. By the
[transfer identity](TT_TRANSFER.md#a-trace-budget-with-a-matrix-identity),
$F$ is a contraction and
$$
\operatorname{tr}(I-F^*F)=1-d^2 .
$$
Thus its nine singular values $f_i$ are in $[d,1]$.
We claim
$$
\begin{aligned}
11-Q/2 &=d^2+\|X(P_A-P)\|_F^2,\\
Q/2-9 &=d^2+\|C(P_A-P)\|_F^2. \tag{3}
\end{aligned}
$$
For the first identity split the squared norm into blocks on the right.
Since $XR=-X,CR=C$,
$$
\begin{aligned}
\|X(P_A-P)\|_F^2
&=\|X(P_A-P_B)X\|_F^2+\|X(P_A+P_B)C\|_F^2\\
&=\operatorname{tr}X(P_A+P_B)^2-4\operatorname{tr}(P_A X P_B X).
\end{aligned}
$$
Substitute $X=I-C$, use $\operatorname{Re}\operatorname{tr}(P_A P_B C)=-1$
from triangle freedom, and use
$Q/2=3+\operatorname{tr}(P_AP_B)+\operatorname{tr}((P_A+P_B)C)$.
This gives the first identity. The two norms sum to
$\|P_A-P\|_F^2=2\operatorname{tr}(I-F^*F)=2(1-d^2)$, proving the second.

## A lower bound in each reflected plane

Take principal unit vectors $a_i$ of $P_A$ and $z_i$ of $P$ with
$a_i^* z_j=f_i 1_{i=j}$. In corresponding bases of $A$ and $B$
the physical vectors are $a_i$ and $Rz_i$. When $f=f_i<1$, put
$e_\pm=(a_i\pm z_i)/\sqrt{2\pm2f}$ and $x_\pm=\|Xe_\pm\|^2$.
Then
$$
\operatorname{Re}D_{ii}
=\operatorname{Re}a_i^*(I+2R)z_i
=3f-2(1+f)x_++2(1-f)x_- .
$$
Since $|D_{ii}|\le d\le f$, this implies
$$
x_+\ge\frac{3f-d}{2(1+f)}
\ge\frac f{1+f}\ge\frac d{1+d}.
$$
The mixed products cancel on taking real parts, so the argument
also works in the complex case.

On this plane $(P_A-P)^2$ is $(1-f^2)I$.
Common lines with $f=1$ contribute zero. Therefore
$$
\|X(P_A-P)\|_F^2
=\sum_{i:f_i<1}(1-f_i^2)(x_{i,+}+x_{i,-})
\ \ge\ \frac{d}{1+d}(1-d^2).
$$
Together with (3) this gives (1).

## How many singular values can be small?

The same calculation retains the full singular list:
$$
\begin{aligned}
11-Q/2
&\ge d^2+\sum_i f_i(1-f_i)
          +\tfrac12\sum_i(1-f_i)(f_i-d)\\
&=1+\tfrac12(1-d^2)-\tfrac{3+d}2\sum_i(1-f_i).
\end{aligned} \tag{4}
$$
Here we used $\sum_i(1-f_i^2)=1-d^2$.
In particular, writing $f_*=\min_i f_i$ gives
$$
Q/2-10\le \frac{(2+d-f_*)(1-d^2)}{2(1+f_*)}.
$$
For $Q>20$ this bounds $f_*$ above. All other squared singular values
have total shortfall $f_*^2-d^2$ from one. Thus for $d$ bounded away
from one, small slack in the upper bound in (1)
forces one singular value of the reflected overlap close to $d$ and the
other eight close to one.

There is a short improvement of the polar argument as well. If
$\eta=11-Q/2\le\sqrt5-2$, then $\eta\ge f_*$. Indeed the bound
just proved is $\eta\ge H(f_*)$ where
$$
H(f)=d^2+(1-d^2)\frac{3f-d}{2(1+f)},\qquad
H(f)-f=\frac{(f-d)(1-2f-2d-d^2)}{2(1+f)}.
$$
Since $d\le\eta\le\sqrt5-2$, we have $H(\eta)\ge\eta$ and $H$
is strictly increasing. This yields $f_*\le\eta$.
