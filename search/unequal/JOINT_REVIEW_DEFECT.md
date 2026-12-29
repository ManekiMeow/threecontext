# Pair differences inside one neighbor list after applying the defect operator

[Optional rows](review_joint_defect.py) · [Independent controls](review_joint_defect_control.py)

This is a necessary condition in every dimension, for real or complex rays,
arbitrary positive probabilities, and any triangle-free extension. No new
coordinates are needed. It couples the [incidence](JOINT_INCIDENCE.md)
defect Grams to the [rectangle](JOINT_RECTANGLE_COV.md) and
[path](JOINT_SWAPPED.md) moments. A separate certificate would be needed
to claim any exclusion using it.

## Derivation

Use full context projections $A,B,C$ of ranks $a,b,c$, state projection
$J$ and $S=2(A+B+C)-3I-3J$. Write $f_i=\sqrt{p_i}g_i$ for phased unit
events $g_i$ and $t_i=10p_i$. Then $S\psi=0$. For $j\in B$ we have

$$
\|Sg_j\|^2=1-9p_j,\qquad
0\preceq BS^2B\preceq (b-9)(B-J).
$$

Indeed $Ag_j\perp Cg_j$ by triangle freedom, so
$2Ag_j+2Cg_j-g_j$ has unit norm and state coefficient $3\sqrt{p_j}$.
Removing the state gives the first identity. The trace on $B$ is
therefore $b-9$ and the state is in the kernel, proving the upper bound.

Fix $i\in A$ with $m$ neighbors $L$ in $B$. Put $P_j=g_j g_j^*$,
$X_j=10f_j^*f_i$ and use a two-column list at each $j\in L$,

$$
U_j=(f_j,P_jf_i),\qquad U=\sum_{j\in L}U_j=(R,V).
$$

Here $R=\sum_{j\in L}f_j$ and $V=B f_i$. For a Hermitian operator $K$
positive on $B$ define $G_K(U)=100\operatorname{Re}(U^*KU)$.
In particular $K$ can be $S^2$ or $(b-9)(I-J)-S^2$.
The sum of the Grams of all pair differences is PSD,

$$
C_K=\sum_{\{j,k\}\subseteq L}G_K(U_j-U_k)
=m\sum_{j\in L}G_K(U_j)-G_K(U)\succeq 0.
$$

This retains the correlation between the two columns after applying
the same operator to every neighbor. Let $T=G_I(U)$, $H=G_{S^2}(U)$,
$P=G_J(U)$ and $W=\sum_{j\in L}G_J(U_j)$. The four matrices are available.

* $T,H$ use the principal rows $1,3$ of the two incidence tables
  $\mathcal T,\mathcal R$ with indices starting at zero.
* With $M=\sum_{j\in L}t_j$, $P$ is the outer product of $(M,t_i)$.
* The state coefficients in slot $j$, on multiplying by ten, are
  $(t_j,X_j)$. Thus $W$ has entries
  $\sum t_j^2,\sum t_j\operatorname{Re}X_j,\sum |X_j|^2$,
  from `wedge_second`, `rect_mix`, `path_edge` respectively. Use the
  indicated **modulus square** over the complex field.

Both columns of each slot lie along $g_j$, so
$G_{S^2}(U_j)=(1-9p_j)G_I(U_j)$ and
$G_J(U_j)=p_j G_I(U_j)$. The untransformed slots are orthogonal,
giving $\sum G_I(U_j)=T$. Consequently the tests are

$$
\begin{aligned}
C_{S^2} &= m(T-9W)-H\succeq0,\\
(b-9)\big[m(T-W)-T+P\big]-C_{S^2}&\succeq0.
\end{aligned}
$$

The first diagonal of the first test is
$10mM-9m\sum_{j\in L}t_j^2-H_{11}$, with $H_{11}$ referring to the
$R$ column. The previous restriction by the trace on $L$ gives
$10mM-9M^2-H_{11}$. The pair differences subtract another
$9\sum_{j<k}(t_j-t_k)^2$ from this old slack. The new off-diagonal
simultaneously uses the probability times the overlap on each edge.

The same argument on $B\setminus L$ uses the single column $f_j$.
Its sum is $\psi-R$, so $S(\psi-R)=-SR$ and
$(I-J)(\psi-R)=-(I-J)R$. Replace $m$ by $b-m$, $T$ by
$100-10M$, $W$ by $\sum_{j\notin L}t_j^2$ and $H$ by its first diagonal.
The total $G_{I-J}(\psi-R)$ equals $T_{11}-P_{11}$ in the original
two-column notation. These give two scalar tests. All tests are
averaged over the ordered degree indicator, with a factor $b$ on
pair averages that sum over the second endpoint. The formulas include
the cases of empty or singleton lists.

## Reproduction

After the joint covariance, incidence, path and joint rectangle
families, call `review_joint_defect.apply(s)`. Run
`python3 -B -S review_joint_defect_control.py` to reconstruct the entries
by explicit differences. On H33 and its two labelled refinements,
30, 110 and 260 entries agree and all these additional PSD and scalar
tests hold by exact arithmetic. On the [formal complex example](review_joint.py)
the 150 entries agree as identities. The latter input is indefinite
and gives no feasibility evidence.
