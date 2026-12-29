# A neighbor with at least two onward contacts

**Theorem.** In any positive three-context GHZ realization with
$|A|=10$, take any $x\in A$. Among the actual neighbors of $x$ in
$C$ there is some $c$ with at least two actual neighbors in $B$.
Both other sizes, the probabilities, field and dimension are arbitrary.
The conclusion persists under every triangle-free extension.

This strengthens the [consecutive-singleton exclusion](NO_CONSECUTIVE.md).
For instance, take any two columns $b,d$ in the opposite context $B$.
A row $x$ missing only $b,d$ must see some member of $C$ whose list is
**exactly** $\{b,d\}$. This pins down the list even in extensions.

## Splitting into orthogonal planes

Use state-weighted vectors $f_i$ of squared norms $p_i$ summing to
the state $\psi$ in each context. Use real parts of Hermitian products,
taking projections before real parts. Suppose that every $C$ neighbor
of $x$ sees only one member of $B$. Group these neighbors by their
unique $B$ contact. For one group write $c$ for its sum of weighted
vectors, $w$ for the weighted vector of its unique contact, and
$$
X=p_x,\quad y=\|c\|^2,\quad W=\|w\|^2,\quad h=(f_x,c).
$$
We have $(c,w)=y$, $f_x\perp w$, and $\sum h=X$. The vectors $c,w-c$
are orthogonal with squared norms $y,W-y$ and are orthogonal to the
vectors from all other groups. Omit groups with $h=0$. Each remaining
group has $W>y$ since $c=w$ would give $h=0$. Bessel yields
$$
\sum h^2\left(\frac1y+\frac1{W-y}\right)\le X. \tag{1}
$$

For $i\in A$ put $V_i=2(P_B+P_C)f_i-f_i$, using the full context
projections. As before $\|V_i\|^2=p_i$, $(V_i,\psi)=3p_i$ and
$\sum V_i=3\psi$. Write $U=3\psi-V_x$ and
$R_i=V_i-U/9$ for the nine rows outside $x$. Then
$$
\sum_{i\ne x}R_i=0,\qquad
9\sum_{i\ne x}\|R_i\|^2=9(1-X)-\|U\|^2=8X.
$$

In a group let $L$ be the set of $k$ neighbors of $w$ in $A$.
It is nonempty and excludes $x$. Set $D=9\sum_{i\in L}R_i$.
Since every summand of $c$ sees only $w$, we have $P_B c=(y/W)w$
and $(P_C f_x,w)=h$. For the latter, each $C$ neighbor in the
group projects $w$ to its own weighted vector, while every other
$C$ neighbor of $x$ is orthogonal to $w$. Thus
$(V_x,w)=2h$ and $(V_x,c)=h$.
Each $i\in L$ misses the group and satisfies
$(V_i,w)=(f_i,w)$ and $(V_i,c)=2(y/W)(f_i,w)$.
Summing gives
$$
(D,c)=(18-3k)y+kh,\qquad
(D,w-c)=(9-3k)(W-y)-9y+kh.
$$
If $k=9$, then $D=0$, so the first identity forces $h=y$ and the
second $W=y$, impossible.

For $1\le k\le8$ let
$$
E=\frac{(D,c)^2/y+(D,w-c)^2/(W-y)}{k(9-k)}.
$$
The vector $D$ is a combination of the nine $R_i$ with coefficients
$9\mathbf1_{i\in L}-k$ of squared sum $9k(9-k)$. Cauchy applied
to the projections on each plane followed by orthogonality of the
planes gives
$$
\sum E\le9\sum_{i\ne x}\|R_i\|^2=8X. \tag{2}
$$

## The scalar inequality

For each remaining group,
$$
E+4h^2\left(\frac1y+\frac1{W-y}\right)>12h. \tag{3}
$$
Indeed set $s=(W-y)/y>0$ and $t=h/y$. Multiply the difference of the
two sides by $sk(9-k)/y$. The result is
$$
3k(12-k)(s+1)t^2-18k(3s+1)t+
9(s+1)\big((k-3)^2s+9\big).
$$
The leading coefficient is positive. The negative of its discriminant
divided by $108k$ is
$$
(12-k)(s+1)^2\big((k-3)^2s+9\big)-3k(3s+1)^2.
$$
Its coefficients in ascending order for the eight values of $k$ are

| $k$ | $1$ | $s$ | $s^2$ | $s^3$ |
|---:|---:|---:|---:|---:|
|1|96|224|160|44|
|2|84|154|56|10|
|3|72|108|0|0|
|4|60|80|−20|8|
|5|48|64|−16|28|
|6|36|54|0|54|
|7|24|44|16|80|
|8|12|28|20|100|

For $k=4,5$ the nonconstant part is $s$ times a quadratic with
positive leading coefficient and negative discriminant. Thus (3)
holds in all cases. Adding it over the groups contradicts (1) and
(2) since $\sum h=X>0$.
