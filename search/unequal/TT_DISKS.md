# Independent complex perturbations of each overlap

**Theorem.** Take two tens in a positive GHZ realization, in any
dimension and over either field. The third context has arbitrary size.
Use the full matrices $T=A^*B$, $K=A^*CB$ with isometries $A,B$ of
the ten-event contexts and projection $C$ of the third. Phase events
so that $s=A^*\psi=\sqrt p$ and $t=B^*\psi=\sqrt q$ are positive.
Let $H$ be the adjacency matrix between the tens in **any**
triangle-free extension.

Define two families of ten-by-ten complex matrices $L$.

* On the support of $H$, choose each entry independently in the
  **closed disk with diameter joining**
  $1$ and $T_{ij}/(3s_it_j)$. Use zero elsewhere.
* Alternatively, on the support of $J-H$, choose each entry
  independently in the closed disk with diameter joining
  $1$ and $2K_{ij}/(3s_it_j)$. Use zero elsewhere.

Here $J$ denotes the all-ones matrix. In either family
$$
\boxed{L,\quad J-L,\quad
  \left.(I-J/10)L(I-J/10)\right|_{\mathbf1^\perp}
  \text{ are invertible.}}
$$
The theorem treats each family separately.

In particular $T$ and $K$ remain invertible when **each imaginary
part is independently multiplied by a number in $[0,1]$**. For a
complex number $z$, all these changes lie in the stated disk
because $\operatorname{Re}z$ lies on the circle with diameter $[1,z]$
by the right angle there. In the real case one may independently move
each direct contact toward $3s_it_j$, or each two-step product on
a noncontact toward $3s_it_j/2$.

Another consequence concerns real members $L$. Put $B_0=H$ in the
first family and $B_0=J-H$ in the second. Both $L B_0^{-1}$ and
$B_0^{-1} L$ have **all principal minors positive**. Indeed replace
any subset of rows of $B_0$ by the rows of $L$. The determinant
retains its sign along the straight path, and the ratio of
determinants is the corresponding principal minor of $L B_0^{-1}$.
Replacing columns gives the other assertion.

## A boundary case of the reflection inequality

Write $F=2K-T$, $D=T+2K-3st^*$, $\Sigma=J-2H$, and
$Z=3\operatorname{diag}(s)\Sigma\operatorname{diag}(t)$.
As in [the sign-rank proof](TT_SIGN_RANK.md), $F$ is a contraction,
$Ft=s$, $F^*s=t$, $Dt=D^*s=0$, and
$$
F-Z=\Sigma\odot D,\quad
\|F_i\|^2=9p_i+\|D_i\|^2,\quad
d^2:=\|D\|_F^2=\|F\|_F^2-9,\quad
0<d\le\sigma_{\min}(F).
$$
A subscript $i$ denotes a row. The same norm identity holds for
columns, and $\odot$ is entrywise multiplication.

Set $H'=L$ in the first family and $H'=J-L$ in the second.
Form $Z'$ from $H'$ just as for $Z$, and put $G=F-Z'$.
The disk condition says precisely
$$
|G_{ij}|\le |D_{ij}|
$$
at each variable cell. The two diameter endpoints for $G_{ij}$
are $D_{ij}$ and $-D_{ij}$. Equality holds at every fixed cell.
Thus $\|G\|_F\le d$.

Any claimed failure would give a unit vector $v\perp t$ with
$Gv=Fv$. For the compression, take $w$ of sum zero mapped to a
constant by $H'$ and let $v$ be $\operatorname{diag}(t)^{-1}w$
after normalization. Then $Z'v$ is a multiple of $s$ while $Fv\perp s$.
Since $\|Gv\|\le d\le\|Fv\|$, we have $Z'v=0$. For singularity
of $H'$ or $J-H'$ start instead with a nonzero kernel vector $w$
and normalize as before. Now $Z'v=\pm3\beta s$ where $\beta=t^*v$.
Therefore
$$
d^2\ge\|Gv\|^2\ge4|\beta|^2+d^2(1-|\beta|^2)
$$
by separating the state direction. Thus $\beta=0$ and again $Z'v=0$.

Consequently equality holds throughout
$\|G\|_F\ge\|Gv\|=\|Fv\|\ge d$. With $u=Fv/d$,
$$
G=d\,uv^*,\qquad |G_{ij}|=|D_{ij}|,\qquad
FF^*=I-(1-d^2)uu^*.
$$
Indeed $G$ vanishes on $v^\perp$, and $F$ is isometric there since
the full trace $1-d^2$ of $I-F^*F$ occurs at $v$. Also $F^*u=dv$.
The row and column norm identities now give
$$
|u_i|^2=1-9p_i=:\delta_i,\qquad |v_j|^2=1-9q_j=:\epsilon_j.
$$

## The forced neighbor masses

For row $i$, let $N_i$ denote the contacts in $H$. Write
$k_i=|N_i|$, $m_i=\sum_{j\in N_i}q_j$, and
$\rho_i=\sum_{j\in N_i}\epsilon_j=k_i-9m_i$.
Set $D_{ij}=\xi_{ij}G_{ij}$ with $|\xi_{ij}|=1$, freely choosing
the phase at zeros to match the fixed entries.

In the first family $D=G$ on noncontacts. As $Dt=Gt=0$, the sums
over contacts against $t$ agree. By the state equation,
$$
(1-3m_i)s_i=\sum_{j\in N_i}D_{ij}t_j
=d\,u_i\sum_{j\in N_i}\bar v_j t_j .
$$
On the other hand $Zv=(G-\Sigma\odot D)v$ since $Fv=Gv$, so
$$
-6s_i\sum_{j\in N_i}t_j v_j
=d\,u_i\sum_{j\in N_i}(1+\xi_{ij})\epsilon_j .
$$
Multiply this last relation by $d\bar u_i$, use the conjugate of
the preceding one and take real parts. This gives
$$
0\le 3p_i(3m_i-1)=p_i(k_i-3-\rho_i)
\le d^2\delta_i \rho_i\le\delta_i\rho_i. \tag{1}
$$
In the second family $D=-G$ on contacts. Thus the right side in
the first relation changes sign. In the second relation replace
the sum by $\sum_{j\notin N_i}(1-\xi_{ij})\epsilon_j$. Now
$3p_i(1-3m_i)\ge0$. Everything holds in both orders by taking adjoints.

## The contradiction

Any three columns have positive combined deficit. Otherwise all three
have $q_j=1/9$, so by the column norm identity those columns of $F$
are columns of $Z$ of norm one, necessarily orthogonal by contraction.
Two have the same degree parity and hence unweighted sign product
two modulo four. Their weighted product multiplied by nine subtracts
a signed sum of the row deficits of absolute value at most one,
contradicting orthogonality. The same holds for any three rows.
Consequently $m_i<1/3$ at $k_i\le3$, and $m_i>1/3$ at $k_i\ge4$
using the cap $q_j\le1/9$ and strictness on the six missed columns
when $k_i=4$.

The second family would therefore force every degree at most three,
contrary to [Theorem 3.22e](../../exclusions/96-subcubic-independent.md).
For the first family every degree lies between four and eight by (1)
and [the consecutive singleton obstruction](NO_CONSECUTIVE.md).
Use the deficit sum of [the principal-cosine proof](TT_PRINCIPAL_BOTTOM.md).
Inequality (1) gives
$$
\rho_i+(9-k_i)\delta_i
\ge (k_i-3)\frac{1-\delta_i}{1+8\delta_i}+(9-k_i)\delta_i
>37/40.
$$
For the last step use affinity in degree. Subtract $37/40$ and
multiply by $40(1+8x)$ at $x=\delta_i$. Degrees four and eight
give $1600x^2-136x+3$ and $320x^2-456x+163$, both positive.
Summing the left side over the twenty events gives exactly eighteen,
since the terms containing degrees cancel the neighbor sums and
both deficit totals equal one. This contradicts $20(37/40)>18$.
