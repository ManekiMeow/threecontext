# Row sums for the simplex moments

Use the [two-sided simplex notation](JOINT_SIMPLEX.md), in particular
$R=\sum_{b\in N_B(x)}f_b$, $T=\sum_{c\in N_C(x)}f_c$, and
$P_A,P_B,P_C$ for the three full projections. This argument works
for all sizes, degrees, dimensions and probabilities over both
fields. Some identities require a maximal triangle-free extension.

**At degree two into $B$ all four cross moments are determined by
earlier coordinates.** Indeed the only possible indices are $h=k=1$,
by the rule $h+k\le m$. The following balances hold at every degree,
with $L_h^{ij}=\sum_{k\ge1} W_{hk}^{ij}$.

## Balances without maximality

The projections of $R$ onto all zero-count groups vanish. Also $P_xR=f_x$
and $P_C R$ is orthogonal to $f_x$ by triangle freedom. Hence
$$
\sum_{h\ge1}X_{Ah}^1=P_A R-f_x,\qquad
\sum_{k\ge1}X_{Ck}^1=P_C R.
$$
This gives
$$
L_h^{01}=10[(P_C X_{Ah}^0,R)]_d,\qquad
\sum_{h\ge1} L_h^{11}=10[(P_A R,P_C R)]_d .
$$
For the first expression sum over partners $y\in A-\{x\}$ with
$h_y=h$, multiplying the pair average by $a-1$. The product
$(P_C f_y,R)$ is available in that pair. For the second use the
[incidence projection](JOINT_INCIDENCE.md) of $R,P_C R$ onto $A$.
The incidence entries use scale 100, so multiply the simplex side
of that equality by ten in the code.

## Maximal extension

Here $h_y=0$ for $y\in C$ precisely when $y\in N_C(x)$.
Consequently $\sum_{k\ge1}X_{Ck}^0=\psi-T$. Thus
$$
\begin{aligned}
L_h^{00}&=10[(X_{Ah}^0,\psi-T)]_d,\\
L_h^{10}&=10[(X_{Ah}^0,R)-(X_{Ah}^1,T)]_d,\\
\sum_{h\ge1}L_h^{10}&=10[\|R\|^2-(P_A R,T)]_d.
\end{aligned}
$$
In the last line $(f_x,\psi-T)=0$. Again use the incidence entries
for the exact-degree total. For each fixed $h$ the term
$(X_{Ah}^1,T)$ comes from the [mixed swapped projections](JOINT_SWAPPED.md)
summed over the second common count and partner degrees. These use
the clipped root degree. Sum the middle equality over the corresponding
exact degrees before imposing it. The first equality is available at
the exact degree directly from the partner products.

## Two enlarged matrices

Take 100 times the averaged Grams of the following lists.

1. Append $T-f_x$ to the second ordinary list in
   [the simplex note](JOINT_SIMPLEX.md). Its product with $R-f_x$
   is $-p_x$. It is orthogonal to all the $C$ groups. Its products
   with the $A$ groups are available from the pair entries and
   the identity for $L_h^{10}$, used now in the reverse direction
   to give the term at the exact root degree.
2. Take $P_A T-f_x,P_A P_C R,\psi-f_x$ and both $X_{Ah}^i$ columns
   for every positive $h$. The first two columns use the projected
   incidence entries. Their products with the groups use the first
   construction and the row sums $L_h^{i1}$ respectively.

Use [joint_simplex_two.apply(s, blocks)](joint_simplex_two.py)
after the incidence and full simplex constructions, passing the
dictionary returned by `joint_simplex.apply(s)`. Omitting the blocks
adds only the linear balances. Set `paths=False` for just $L_h^{00}$
after the ordinary simplex version. Set `maximal=False` to retain
only the first section's balances. There are no new variables.
The [control](control_simplex_two.py) checks all equations and
reconstructs every added Gram entry from the event vectors on H33
and its two refinements. Run **python3 -B -S control_simplex_two.py**.
