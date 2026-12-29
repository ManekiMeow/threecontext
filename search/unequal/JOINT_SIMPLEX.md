# Coupling the two sides of a neighbourhood by a regular simplex

[Implementation](joint_simplex.py) and [exact controls](control_simplex.py).
Fix an order $A,B,C$ of sizes $a,b,c$, an event $x\in A$ with ordered
degree $d$, and $S=N_B(x)$ of size $m$. Let
$R=\sum_{b\in S}f_b$, $T=\sum_{z\in N_C(x)}f_z$. Use
$P_y=g_yg_y^*$ and $(u,v)=\operatorname{Re}(u^*v)$.
This construction works for any positive realization and any triangle-free
extension. The groups are defined by the extension even if some added edges
have zero amplitude.

For $y\in (A-\{x\})\cup C$ put $M_y=S\cap N_B(y)$, $h_y=|M_y|$.
For each side $J=A,C$ and each $h>0$ form the two columns
$$
X_{Jh}^0=\sum_{y\in J:h_y=h} f_y,\qquad
X_{Jh}^1=\sum_{y\in J:h_y=h} P_y R ,
$$
always excluding $x$. Distinct groups on one side are orthogonal. Across
the two sides introduce the moments
$$
W^{ij}_{hk}=10[(X_{Ah}^i,X_{Ck}^j)]_d.
$$
Brackets average over physical orders of the given sizes and a uniform
root with the indicator of degree $d$ **inside** the average.
Every new variable has modulus at most ten by contraction and Cauchy.
If $h+k>m$ both lists meet, so every term in the product vanishes
by triangle freedom. Only $h+k\le m$ needs variables.

## Two ordinary matrices

Take ten times the averaged real Gram of the following lists.

1. $\psi,f_x,R,T,P_Bf_x,P_Cf_x$ and the $X^0$ columns on **both** sides.
   All entries against the first six use the two-root data.
   On the $C$ side the terms against $f_x,T,P_C f_x$ vanish because
   $h>0$.
2. $\psi-f_x,R-f_x$ and both $X^0,X^1$ columns on both sides.
   The two leading vectors are obtained by removing their projection
   onto $x$. Each has scalar product with every $X$ unchanged by
   this removal.

Write $\mu,\alpha,\nu$ for ten times the averaged entries of the
two-by-two Gram of one group, in upper triangular order. Before averaging
and scaling they are
$$
\sum_y p_y,\quad \sum_y(f_y,R),\quad \sum_y\|P_yR\|^2.
$$
These also give the entries against $\psi,R$ as the two rows of the
same matrix. The first two use the base pair moments and the last uses
[swapped sums](JOINT_SWAPPED.md). Multiply pair averages by $a-1$ for
$A$ and $c$ for $C$. Use the order $(a,c,b)$ on the latter side and
reverse the root degree. If several exact root degrees have the same
clipped degree, keep nonnegative partial sums adding up to the known
total, for each side and $h$. Each partial sum is at most ten.

## Two matrices with simplex labels

Suppose $m\ge2$. Use labels $w_b$ for $b\in S$ with
$w_b\cdot w_u=m[b=u]-1$. Thus the sum of labels vanishes.
Define
$$
Y_{Jh}^0=\sum_y f_y\otimes\frac1h\sum_{b\in M_y} w_b,\qquad
Y_{Jh}^1=\sum_y\sum_{b\in M_y}P_y f_b\otimes w_b
$$
with the same groups as above. Write
$L=\sum_{b\in S} f_b\otimes w_b$ and
$H=\sum_{b\in S} P_b f_x\otimes w_b$. Use the same normalized
Gram construction on these two lists, clearing denominators by
$\operatorname{lcm}(1,\ldots,m)$.

1. $L,H$ and all $Y^0$.
2. $((I-P_x)\otimes I)L$ and all $Y^0,Y^1$.

The $h=m$ columns of type zero vanish and can be dropped. Contact
across the two sides requires disjoint masks. Each cross product
of labels is then $-1$, giving **exactly $-W^{ij}_{hk}$**. The first
ordinary and simplex matrices in particular contain the squared-norm
[local simplex inequalities](SIMPLEX.md) by linear combination, with
the simplex coefficients there divided by $\sqrt{m-1}$.

Within one group the entries now read
$$
\frac{m-h}{h}\mu,\qquad \frac{m-h}{h}\alpha,\qquad mE-\nu,
\qquad E=10\left[\sum_y\sum_{b\in M_y}\|P_y f_b\|^2\right]_d .
$$
Indeed the mean label of a mask has inner product $(m-h)/h$ with
every one of its members. The last entry expands the squared norm
using the label products. Use [the exact energy sums](JOINT_SCATTER.md)
with the same rule for splitting clipped classes, and $E=\nu$ for
$h=1$. The sum $E$ is at most ten by orthogonality within the side.

The leading square of $L,H$ is $m-1$ times the corresponding ordinary
one for $R,P_B f_x$ by orthogonality in $B$. Each product against
$Y^0$ is $(m-h)/h$ times the corresponding ordinary product.
The product of $L$ against $Y^1$ is $mE-\nu$ since $Y^1$ is its
projection onto that group. Removing the $x$ projection from $L$
leaves all products with the two sides unchanged and deducts
$mE_x-10[p_x]_d$ from the diagonal, where $E_x$ is defined as for
$E$ with just $y=x$. Use $b$ times the reversed directed edge energy
average for $E_x$.

## Four exact balances

Set $U_J^0(b)=\sum_{y\in N_J(b)}f_y$, $U_J^1(b)=P_J f_b$ for
a single event $b\in B$. For each $i,j=0,1$ sum over all root degrees.
With $\eta_0(h)=h,\eta_1(h)=1$ we have
$$
a\sum_{d,h,k}\eta_i(h)\eta_j(k)W^{ij}_{hk}
=10\,\mathbb E\sum_{b\ne t\in B}
|N_A(b)\cap N_A(t)|\,(U_A^i(b),U_C^j(t)).
$$
The expectation on the right is over physical orders alone.
Expand first at $x$. In either column type the weighted sum over
groups equals the sum of $U_J^i(b)$ over $b\in S$ after removal of
$x$ on side $A$. Restoring $x$ changes no product since every term
on side $C$ is orthogonal to it. Equal intermediate events give zero
by triangle freedom. Distinct ones occur once for each common root
in $A$. This gives the right hand side using the view $(b,a,c)$ and
multiplier $b(b-1)$, where $b$ in the size tuple denotes the size of
the intermediate context.

## Reproduction

Use `joint_simplex.apply(s, paths=False)` for the first matrices and
the first balance. For all four use `joint_scatter.apply(s, flow=True)`
then `joint_simplex.apply(s)` after `joint.extend`. Run
`python3 -B -S control_simplex.py` to compare each entry to direct
tensor products on H33 and its two labelled refinements. The three
checks cover 479, 3,183 and 8,134 entries including the transposes.
The controls also check all linear equations and positive semidefiniteness.
This adds necessary conditions and makes no exclusion by itself.
