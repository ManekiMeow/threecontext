# Projecting the centered labels onto each partner line

[Optional matrices](review_joint_bessel.py) · [Direct check](review_joint_bessel_control.py)

This augments the [matching test](JOINT_HARMONIC.md) with the actual
line at each position of the label. All entries use just the ordinary
two-root projection data. The test holds over either field for arbitrary
positive probabilities in every dimension and any triangle-free extension.

Fix a physical context order $A,B,C$ of sizes $a,b,c$. For $i\in A$
write $U_i=N_B(i)$, $d_i=|U_i|$, $R_i=\sum_{k\in U_i} f_k$ and
$R_i'=\sum_{k\in N_C(i)} f_k$. Use six ordinary columns and two
more columns that lie in the range of $B$,

$$
Y_i=(\psi,f_i,R_i,R_i',Bf_i,Cf_i),\qquad X_i=(R_i,Bf_i).
$$

For $k\in B$, let $P_k=g_k g_k^*$ be its event projection. Group the
events of $A$ by $d_i$ or by both degrees. For each group $D$ use

$$
W_D(k)=\sum_{i\in D}(b[k\in U_i]-d_i)Y_i,\qquad
V_D(k)=\sum_{i\in D}(bP_k X_i-X_i).
$$

Both sums vanish after summing over $k$. Form the real Gram of
all columns, sum over $k$, multiply by $10/b$ and average over
physical orders with the specified sizes. The $V$ columns test
the components of $W$ on the partner lines. For example, on any
linear combination $w(k)$ of the $W$ columns the map
$w\mapsto\sum_k P_k w(k)$ has squared norm at most $(b-1)/b$.
Indeed its adjoint on $\operatorname{ran} B$ in the subspace of
zero-sum lists sends $x$ to $(P_kx-x/b)_k$, whose squared norm
is $(1-1/b)\|x\|^2$. The new columns test these adjoint vectors
at the two chosen inputs for each group.


## Expanding the slots

Write $T_i=\sum_{k\in U_i}P_k Y_i$. Then

$$
T_i=(R_i,Bf_i,R_i,0,Bf_i,0).
$$

The fourth and sixth columns vanish by triangle freedom, since
every neighbor of $i$ in $B$ is orthogonal to every neighbor of
$i$ in $C$. Also $Bf_i$ is supported on $U_i$.
For any pair $i,j$ write $h=|U_i\cap U_j|$. Using $P_k^2=P_k$
and $\sum_k P_k=B$, the contributions to the blocks divided
by ten are

$$
\begin{aligned}
WW&:\quad (bh-d_i d_j)Y_i^*Y_j,\\
WV&:\quad (bT_i-d_iY_i)^*X_j,\\
VV&:\quad (b-1)X_i^*X_j .
\end{aligned}
$$

Take real parts. For $i=j$ use $h=d_i$ and recover the diagonal
by averaging the left root over the $a-1$ partners. It has
multiplicity $a$ in the sum. Distinct ordered pairs have
multiplicity $a(a-1)$. Both use the same pair Gram at scale ten.

## Controls

Use `review_joint_bessel.apply(s)` for grouping by degree towards
$B$. This gives three matrices of order at most 24 for $(10,10,11)$
with degrees from three to five. Use `full=True` for both degrees.
There are no new variables.


Run `python3 -B -S review_joint_bessel_control.py`.
The check calculates each projected column at every $k$, sums
the actual vectors by group and compares the resulting inner products
entry by entry for both groupings. All 6,528 entries agree on
the [formal complex example](review_joint.py), with no positivity
assertion there. On H33 and its two labelled refinements all 384,
3,392 and 10,432 entries respectively agree, and all their matrices
pass rational Schur complements. These checks do not imply an exclusion.
