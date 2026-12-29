# A gap below one for the largest principal cosine of two tens

**Theorem.** In a positive three-context GHZ realization with two
ten-event contexts, the largest principal cosine $s$ of their spans
off the state satisfies
$$
\boxed{s<29999/30000.}
$$
This holds over either field in any dimension for an arbitrary third
context. In particular the two spans intersect only on the state.
No maximality, degree interval or restrictions on positive probabilities
are imposed.

## The defect at one event

Let $A,B$ have as columns the unit events of the tens, $P_A=AA^*$,
$P_B=BB^*$, and let $C$ be the third context projection. Choose phases
so that $A^*\psi=\sqrt p$, $B^*\psi=\sqrt q$ for the unit state
$\psi$. All three projections fix $\psi$. Write
$$
S=2(P_A+P_B+C)-3I-3\psi\psi^*,\qquad T=A^*B,\qquad D=A^*SB .
$$
For each event $A_i$, $P_B A_i$ and $CA_i$ are orthogonal by triangle
freedom. Hence $(2P_B+2C-I)A_i$ has norm one and state component
$3\sqrt{p_i}$. It follows that
$$
\delta_i=\|SA_i\|^2=1-9p_i,\quad
\epsilon_j=\|SB_j\|^2=1-9q_j,\quad
\sum_i\delta_i=\sum_j\epsilon_j=1.
$$
For a row $i$ let $N$ be its neighbors in the opposite ten, $d=|N|$,
$P_N$ their orthogonal projection, and $L_i=\sum_{j\notin N}\epsilon_j$.
Use the actual nonzero overlaps. Triangle freedom gives
$D_{ij}=T_{ij}-3\sqrt{p_iq_j}$ on $N$. Put $Q_i=\|P_B A_i\|^2$.
Since $\sum_{j\in N}T_{ij}\sqrt{q_j}=\sqrt{p_i}$,
$$
(SA_i)^*P_B A_i=Q_i-3p_i,\qquad
\|P_N SA_i\|^2=Q_i-6p_i+9p_i\sum_{j\in N}q_j.
$$
Thus the following identity is exact.
$$
h_i:=\delta_i-Q_i+3p_i
=\|(I-P_N)SA_i\|^2+p_i(d-4+L_i). \tag{1}
$$

## Approximating the defect by one singular direction

Suppose $e=1-s\le e_0=1/30000$. Take unit vectors
$a\perp\sqrt p$, $b\perp\sqrt q$ with $Tb=sa$, $T^*a=sb$.
Then
$$
\operatorname{Re}(a^*Db)=s+2\operatorname{Re}((Aa)^*C Bb)
\ge s-\tfrac12\|Aa-Bb\|^2=1-2e.
$$
Indeed expand $\|C(Aa\pm Bb)\|^2$ and use contraction.
For $R_i=SA_i-\overline{a_i}Bb$ and $E_i=\|R_i\|^2$ we get
$$
\sum_i E_i=\|SA-Bb\,a^*\|_F^2\le4e,
\qquad \|SB-Aa\,b^*\|_F^2\le4e.
$$
Expand $\|SA_i\|^2-\operatorname{Re}((SA_i)^*P_B A_i)$.
The constant term in $R_i$ is $e|a_i|^2$, and the linear term
pairs $R_i$ with $2\overline{a_i}Bb-(P_B-\psi\psi^*)A_i$ since
$R_i\perp\psi$. The latter vector has squared norm
$Q_i-p_i+4e|a_i|^2$. Therefore
$$
h_i\le e+E_i+\sqrt{E_i(1-7p_i-h_i+4e)}. \tag{2}
$$
At $d\ge5$, (1) gives $h_i\ge p_i>1/50$ by the
[probability floor](TT_HIGH_FLOOR.md). But (2) gives
$h_i\le5e_0+\sqrt{4e_0(1+4e_0)}<1/50$. Thus all degrees between
the tens are at most four.

By [Theorem 3.22e](../../exclusions/96-subcubic-independent.md)
some degree is four. Call the side with more fours $A$, breaking
ties arbitrarily. Write $k$ for its number of fours and
$K=\min(k,3)$. Fix a degree-four row $i$ with $E_i\le4e_0/K$.

## The six missed events cannot have small total deficit

For each missed $B_j$ put $\sigma_{rj}=1$ on contacts with $A_r$
and $-1$ otherwise, and $w_j=(\sigma_{rj}\sqrt{p_r})_{r=1}^{10}$.
Then $w_j$ is a unit column and
$$
(Aw_j)^*(I-2C) B_j=3\sqrt{q_j}.
$$
Indeed on contacts the $C$ product vanishes, and on noncontacts
the direct product vanishes, leaving the sum against $\psi$ of
$I+2C$ applied to $B_j$. For any $m$ such columns let $W$ be
their matrix and $G=W^*W$. Pairing $AW$ with the corresponding
orthonormal reflected events gives
$\sum_j\sqrt{1-\epsilon_j}\le\operatorname{tr}\sqrt G$ by singular
value decomposition.

Within one parity of the degrees the unweighted sign product of
two distinct columns is $2\bmod 4$ since the Hamming distance is
even. The weighted product $9G_{jl}$ subtracts a signed sum of the
$\delta_r$ of absolute value at most one. Hence $|G_{jl}|\ge1/9$ and
$\operatorname{tr}(G-I)^2\ge m(m-1)/81$. Consequently
$$
\operatorname{tr}\sqrt G\le
F(m)=\sqrt{(m+8)/9}+(m-1)\sqrt{8/9},\quad F(0)=0 .
$$
To prove this for $m\ge2$ move the eigenvalues toward one until
the variance bound is tight. This only increases the square-root
sum by concavity. Every resulting eigenvalue is at most
$v=(m+8)/9$ by Cauchy on the other $m-1$ deviations. With $u=8/9$,
$$
\sqrt x=\sqrt u+\frac{x-u}{2\sqrt u}
-\frac{(x-u)^2}{2\sqrt u(\sqrt u+\sqrt x)^2}.
$$
Replacing the final $\sqrt x$ in the denominator by $\sqrt v$ gives a
quadratic upper bound exact at $u,v$. Its sum agrees with that for
$m-1$ copies of $u$ and one of $v$ by the first two moments.

A missed event of degree one or two already has
$\epsilon_j\ge1-9(2209/23425)>0.053$ by the
[small-list bounds](SIMPLEX.md) and [leaf bound](../audit30/input/inputs.md).
Otherwise let $m$ of the six have degree four, so $m\le k$.
For their total deficit $L_i$,
$$
5+\sqrt{1-L_i}\le\sum_{j\notin N}\sqrt{1-\epsilon_j}
\le F(m)+F(6-m).
$$
The first inequality concentrates all deficit on one event by concavity.
The resulting lower bounds $L_i\ge L$ are in the table.

## A scalar contradiction

All decimal entries below denote exact rationals. The table also gives
$u\ge\sqrt{4e_0/K}$ and $0<v\le\sqrt L-2\sqrt{e_0}$.

| $K$ | $L$ | $u$ | $v$ |
|---:|---:|---:|---:|
| 1 | .053 | .01155 | .218 |
| 2 | .039 | .00817 | .185 |
| 3 | .035 | .00667 | .175 |

Restrict the second Frobenius estimate to the six missed columns.
The triangle inequality gives $\|b_{N^c}\|\ge\sqrt{L_i}-2\sqrt e\ge v$.
Writing $r=\sqrt{\delta_i}$, we have $|a_i|\ge r-u$. Thus
$\|(I-P_N)SA_i\|\ge [vr-(1+v)u]_+$. Since $h_i\ge0$, the square
root factor multiplying $\sqrt{E_i}$ in (2) is bounded by
$$
\sqrt{(2+7r^2)/9+4e_0}\le 0.472+0.83r^2
$$
by squaring. Combine (1) and (2) using $p_i=(1-r^2)/9$ to obtain
$$
0\ge c-Jr^2+[vr-w]_+^2,\quad
c=L/9-e_0-u^2-0.472u,\quad J=L/9+0.83u,\quad w=(1+v)u .
$$
For each row $v^2>J$ and the minimum over $r\ge0$ is
$c-Jw^2/(v^2-J)>1/10000$, a contradiction.

[The short arithmetic check](tt_principal_top.py) uses fractions and
integer square roots. Run **python3 -B -S tt_principal_top.py**.
