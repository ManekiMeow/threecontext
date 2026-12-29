# Completing the projected degree classes

[The optional extension](joint_quotient.py) keeps all three projections
of all degree classes in a single Gram matrix. Call
`joint_quotient.apply(s, mode)` after `joint_incidence.apply(s)`. No
population extension need be installed first. Use `full` for complete
ordered degrees or `side` to clip both to $[2,4]$. The ordinary
[class projection tests](JOINT_SPECTRAL.md#projecting-entire-degree-classes)
use only data already in the model. This extension supplies the
remaining mixed products via the nonedge sums.

## Mixed class products

Use the same physical labeling and class sums
$W_U=10\sum_{i\in U}(f_i-p_i\psi)$ for a class $U$ in one context. For
each size order $(a,b,c)$ average over its physical orders $A,B,C$.
For $U\subset A,\ V\subset B$ the only new products are
$$
(BW_U,AW_V),\qquad (CW_U,AW_V),\qquad (BW_U,CW_V).
$$
Here products are real parts of complex inner products. Transposing
the roots keeps the first product and exchanges the latter two.
The rows and columns each sum to zero since the class sums in one
context add to zero. Omit the last row and column of these arrays and
recover them by the zero sums. Each new coordinate is one product
divided by $25$, hence has modulus at most one by
$\|W_U\|^2=100p_U(1-p_U)$ with $p_U=\sum_{i\in U}p_i$.

For example, with four degree classes in each context and two tens,
the three mixed products for different sizes have $3\cdot3^2=27$
coordinates. For the two equal sizes the first product needs six
and the other two together need nine. There are **42 additional
coordinates** in total. The corresponding unreduced arrays have 74.

## Partitioning the nonedge column

Use the [incidence](JOINT_INCIDENCE.md) columns. For $i\in A,j\in B$
write
$$
\begin{aligned}
r&=\sqrt{p_i p_j},& y&=\langle g_j,g_i\rangle,& w&=\langle g_j,Cg_i\rangle,\\
U_j&=y-\langle g_j,ABg_i\rangle,&
V_j&=w-\langle g_j,ACg_i\rangle,& z&=\langle g_j,CBg_i\rangle .
\end{aligned}
$$
In a fixed class pair restore the uncentered products by adding
$\sum_{i,j} t_i t_j$ to each of the three mixed entries, where
$t_i=10p_i$. This gives the sums of
$100r\operatorname{Re}(y-U_j,w-V_j,z)$. Subtract the edge
contribution, which uses $w=0$ and the state row of the edge Gram.
Call the results $L_1,L_2,L_3$. The profile average for a cross pair
has multiplier $ab$ in all these sums.

Fix the first class. Take the nonedge Gram of
$10(w,U_j,V_j,z)$ summed over its roots and their non-neighbors,
averaging only over physical orders. The incidence tables already
sum over partners, so add the appropriate degree tables and multiply
by $a$. Append the scalar columns $10r\,1_{\{j\in V\}}$ for the
different partner classes. Their Gram is diagonal with entries
$\sum t_i t_j$ on the corresponding nonedges. Their products with
the first four columns are respectively
$$
R,\quad -L_1,\quad R-L_2,\quad L_3,\qquad
R=\sum_{\rm nonedges}100r\operatorname{Re}w ,
$$
since $y=0$ there. Sum these columns back to the original state row
and the diagonal entries back to the original state diagonal. An
absent nonedge class pair forces all three $L$'s to vanish.

## Complete Gram and frame tests

Keep all columns $XW_U$ with $X$ any physical projection, omitting
one redundant class from each source. On same-context pairs all
entries use the Gram of the two marks and their two projections
onto the unused contexts. On the diagonal $i=j$ the two projected
vectors are orthogonal by triangle freedom. On a cross pair take the
projections in the same order $A,B,C$ for both classes. Their
three-by-three array of sums is
$$
\begin{pmatrix}
u&u&w_0\\
*&u&*\\
*&w_0&w_0
\end{pmatrix},
\quad
u=(W_U,W_V),\quad w_0=(W_U,CW_V),
$$
with the three stars filled by the mixed class products. Each sum uses
$100$ times the individual weighted inner product minus $t_i t_j$.

For the resulting Gram $M$, let $D$ keep its entries within one target
context and zero the others. Both $M$ and $H_{\rm cap}D-20 M$ are PSD
by the same addition-map argument as for the ordinary class projections.
This works for all positive real or complex events without a dimension
restriction.

## Control

`python3 -B -S control_quotient.py` assigns all coordinates from
physical events and tests all equalities, inequalities and PSD blocks
using exact arithmetic. It also checks every additional matrix entry
against independent vector products, including the partitioned
nonedge columns. The two H33 splits give 1,725 and 3,566 such entries
in `full` mode, and 925 and 951 in `side` mode. Unsplit H33 has just
one class in each context, leaving no extra matrix after elimination.
