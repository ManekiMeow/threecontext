# Weighted bounds for a single neighbourhood

Use the weighted vectors $f_i$ of a GHZ realization, summing to the unit state
$\psi$ in each context. Use real parts of Hermitian products. Fix any
triangle-free extension and an event $c\in C$ with exactly $k\ge 2$ neighbours
$S$ in $A$. Put $q=p_c$, $r=\sum_{i\in S}p_i$. For each $z\in B\cup(C-\{c\})$
let $T=N_A(z)\cap S$ and $h_z=|T|$. There are no assumptions on context sizes
or dimension.

## Two consequences

* If $k=2$, then
  $$
  585625q+3696\sum_{z\in B:h_z=2}p_z+
  48336\sum_{z\in C-\{c\}:h_z=2}p_z\le 55225.
  $$
  In particular $p_c\le2209/23425<5/53$, or $1-9p_c>8/53$.
  Thus in **any ten**, the deficit budget alone allows at most six low events
  toward either context combined. [A joint argument](FIVE_COMBINED.md)
  reduces six to five. Apply also the singleton bound
  $p\le1/25$. A singleton leaves room for at most two other low events.
  When a second ten is present the [seven-row inequality](SEVEN_ROW_STRICT.md)
  reduces this to one.
* If $k=3$, then
  $$
  38r+33q+\frac{128}{25}
    \sum_{z\in C-\{c\}}\binom{h_z}{2}p_z\le16.
  $$
  The last term charges for every pair of neighbours shared with another row.

## General inequality

Take real $x,y>0$ with $y\le\min(x,k-1)$ and arbitrary real $\lambda$. Set
$$
s=y/\sqrt x,\quad a_B=\sqrt x,\quad a_C=(k-1)/\sqrt x,\quad
g_D=\frac{2(1+s a_D)}{1+a_D^2}\quad(D=B,C).
$$
For $1\le h\le k$ define $u_h=(k-h)/(h(k-1))$,
$b_D(h)=g_D/(1+s a_D u_h)$ and
$$
P_D(h)=2b_D(h)-b_D(h)^2(1+a_D^2u_h)
=\frac{2g_D(a_D^2-s a_D)(1-u_h)}
{(1+a_D^2)(1+s a_D u_h)^2}\ge0,
\qquad P_D(0)=0.
$$
Then
$$
\begin{aligned}
1\ \ge
&[2\lambda(g_B+g_C-1)-(1+s^2)\lambda^2]r
 +[(1+\lambda)^2-2\lambda g_C]q\\
&+\sum_{z\in B}P_B(h_z)p_z+
\sum_{z\in C-\{c\}}P_C(h_z)p_z .
\end{aligned}
$$
In the examples above take $(x,y,\lambda)=(8/39,12/65,130/47)$ and
$(1,1,5/4)$, respectively. More generally
$\lambda=2(g_B+g_C-1)/(1+s^2)$ cancels $r$.

**Proof.** Take $k$ unit simplex vectors $w_i$ with off-diagonal inner
products $-1/(k-1)$. Write $e=(1,0)$ and $Y_i=(1,s w_i)$. For each $z$ in
$D=B,C-\{c\}$ with nonempty $T$ take
$$
v_z=b_D(h_z)(1,a_D\bar w_T),\qquad
\bar w_T=\frac1{|T|}\sum_{i\in T}w_i,
$$
and take $v_z=0$ for empty $T$. Then $\|\bar w_T\|^2=u_{h_z}$ and
$Y_i\cdot v_z=g_D$ whenever $i\in T$. Across opposite sides, disjoint
nonempty masks give $v_z\cdot v_{z'}=0$ since $a_Ba_C=k-1$.
Intersecting masks give $(f_z,f_{z'})=0$ by triangle freedom. Also
$(f_c,f_z)=0$ whenever $v_z\ne0$. Finally
$$
\sum_{i\in S}(f_i,f_c)=q,\qquad
\sum_{i\in S}\sum_{z\in D:i\in T}(f_i,f_z)=
\begin{cases}r&D=B,\\r-q&D=C-\{c\}.\end{cases}
$$
Consequently the left side minus the right side is exactly
$$
\left\| e\otimes(\psi-(1+\lambda)f_c)
+\lambda\sum_{i\in S}Y_i\otimes f_i
-\sum_{z\in B\cup(C-\{c\})}v_z\otimes f_z\right\|^2.
$$
