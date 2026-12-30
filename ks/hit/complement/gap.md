# A uniform gap at six rows without complementary contacts

Let four disjoint covers and six more rows of size $d\le10$ be
cliques in a graph prescribing orthogonality. Suppose no transversal
avoiding the prescribed edges hits all six rows. Represent the vertices
by rank-$r$ projections in dimension $dr+s$. Use trace and trace norm
divided by $r$ throughout and call these $\tau,\|\cdot\|_1$. Put
$$
 \delta=\sum_{x\ne y}\|P_xP_y\|_1
$$
over ordered pairs carrying complementary triples of labels. Then
$$
 \varepsilon=s/r+\delta>2\cdot10^{-9}.
$$
In particular the gap $s/r>2\cdot10^{-9}$ holds if the graph prescribes
orthogonality between every two vertices carrying complementary
triples. The proof uses the same integer certificates as the
[complementary-pair theorem](triple10.md).

Suppose $\varepsilon\le2\cdot10^{-9}$. The [earlier gap bounds](../sixgap.md)
give some triple membership and exclude higher memberships.
Retain the notation $O,L,D,T$ and put $t=\tau(T)$. Let $E_C,E_R$
be the sums of unused projections over covers and rows, of normalized
traces $4s/r,6s/r$ respectively. Then
$$
 D=2I+O-2T+E_C-E_R,\qquad
 L=2I+T-2O-2E_C+E_R .
$$

## Approximating the global projection

Put $T_0$ equal to the projection onto the span of the triply used
ranges. Then $\|T-T_0\|_1\le\delta$. Indeed concatenate isometric
frames for the ranges into a matrix $V$. Its Gram matrix differs
from the identity by a matrix of trace norm at most $\delta$, by
summing the trace norms of its off-diagonal blocks. Only pairs with
complementary triples can contribute. Now $VV^*=T$ has the same
nonzero eigenvalues as the Gram matrix. In particular
$1\le t\le d+\varepsilon$, so the integer $t$ is at most ten.

Interpret the verifier's $T$ as $T_0$, and its $L,D$ as
$$
 L_0=2I+T_0-2O,\qquad D_0=2I+O-2T_0.
$$
The trace norm errors of $L_0,D_0$ are at most
$14\varepsilon,10\varepsilon$ respectively. Let $P$ be the
projection onto the span of the omitted ranges as before. Write
$\eta(A)=\tau(A_-)$ for the trace of the negative part of a
self-adjoint operator. The expression for $L$ gives
$$
 \eta(I+T_0/2-O)\le3\varepsilon,\qquad
 \eta(3P-2O)\le6\varepsilon .
$$
Here and below we use monotonicity of $\eta$ in decreasing Loewner
order, by the variational formula
$\eta(A)=\max_{0\preceq C\preceq I}-\tau(CA)$.

Take $W=P_x$ at each triply used vertex and keep the three retained
group types $B,S,H$ of the earlier proof. Ignore any retained
triply used vertices. The four leading letters are now $W,I-P$,
$U=(O-B)/2,T_0-W$. All rules reducing words, including triangle
zeros, are exact. We have $\|U\|\le2$, $\eta(I-U)\le3\varepsilon/2$.
Replacing $U$ by $\min(U,I)$ one occurrence at a time in a trace
of length at most four costs at most $4\cdot2^3\cdot3\varepsilon/2$
by the trace norm inequality. Thus every moment has modulus at most
$d+s/r+48\varepsilon<11$.

## Errors in the verifier

We bound scalar errors by $2000\varepsilon$. This means absolute
error for equalities and a lower bound of $-2000\varepsilon$ for
inequalities. The trace is averaged over all $t$ choices of root
and all cover permutations as before.

* The dimension inequality loses at most $s/r$.
  The rank comparison $\tau(P)\le\tau(O)$ is exact.
  The equality for $\tau(T_0)=t$ and each averaged equality
  $\tau(T_0Y)=t\,\tau(WY)$ lose at most $4^3\delta$, since
  $Y$ uses at most three factors from $O,T_0,P$.
* For a retained cover $M$, $\|W(I-M)\|_1\le\varepsilon$,
  from its unused projection and the ignored triple contacts.
  In $W(L_0-S)$ and $W(D_0-H)$ the errors have trace norms at
  most $14\varepsilon$. Since $WD_0=WO$,
  $\|W(H-B)\|_1\le10\varepsilon$. Two additional letters cost
  a factor at most four.
* For $\tau(T_0(O^2-O))$, replacing $T_0$ by $T$ costs at most
  $12\delta$. Now $WO=WB$ and $H^2=H$. In the trace at $W$,
  replacing $B^2-B$ by $H^2-H$ costs at most
  $(3+1+1)10\varepsilon$, by expanding
  $B^2-H^2=(B-H)B+H(B-H)$. There are at most ten roots.
* In the double-group argument at a retained vertex $y$, denote the
  common singleton and omitted sums by $J,V$ and set $A=J+2V/3$.
  Again $J$ is a projection perpendicular to $V$. As $V\preceq O$,
  $\eta(I-A)\le2\varepsilon$. For $A'=\min(A,I)$ we get
  $$
   \| W(2A'-I)P_y-(7/3)WP_y\|_1\le8\varepsilon.
  $$
  Indeed $2A=(2/3)J+(4/3)(J+V)$. Expanding between $W,P_y$
  in the missing row and in the two remaining covers costs at most
  $(2/3+8/3)s/r$, and clipping costs at most $4\varepsilon$.
  The two operators in the norm have operator norms at most $1,7/3$.
  Thus the difference in their squared normalized Hilbert–Schmidt
  norms is at most $(1+7/3)8\varepsilon$. The first square is at
  most one, so $5\tau(WP_y)\le 1+25\varepsilon$. Each group has
  at most ten vertices.
* For each exterior operator $Q$ and each positive test operator
  in the earlier verifier, $\|Q\|\le9$ and
  $\eta(Q)\le14\varepsilon$. For $3I-2B-S$ use
  $3I-2B-S\succeq I-T_0+L_0-L$.
  For a retained cover projection $M$, $M-MWM\succeq0$ and
  $\|W-MWM\|_1\le2\|W(I-M)\|_1\le2\varepsilon$, which controls
  $M-W$.
  The operator $3I-2H-S$ is still positive by the retained row
  sums. The other claims follow from the bounds above, using
  $0\preceq O\preceq4I$ and $0\preceq S\preceq3I$.
  Replacing both exterior operators by their positive parts in
  a Gram matrix changes each entry by at most
  $2\cdot14\cdot9\cdot 2^2\varepsilon$. The resulting matrix is
  positive semidefinite.
* For the scalar tests of $A^2-A$, the unperturbed $A$ is a sum
  of vertex projections of operator norm at most four. The perturbed
  version has operator norm at most nine and trace norm error at most
  $14\varepsilon$, so the trace error is at most
  $(9+4+1)14\varepsilon$. For $A(A-I)^2$ its trace is bounded below
  by $-(9+1)^2\eta(A)$. The diagonal square tests involving
  $T_0,O$ remain exact.
* Put $N=I+T_0/2$ and $Y=N^{-1/2}ON^{-1/2}$.
  Then $\eta(I-Y)\le3\varepsilon$ and $\|Y\|\le4$, giving
  $\eta(Y-Y^2)\le12\varepsilon$. The tested operator
  $Z=3O-3O^2+OT_0O=3N^{1/2}(Y-Y^2)N^{1/2}$ satisfies
  $\eta(Z)\le54\varepsilon$ and $\|Z\|\le48$.
  Hence $\tau(QZ)\ge-(9\cdot54+48\cdot14)\varepsilon$.
  Words with opposite equal letters still have nonnegative trace.

## Integer check

Run `python3 -I gap.py` beside the earlier verifier and certificates.
Each Gram vector $v$ contributes an error of at most
$2000\varepsilon(\sum_i|v_i|)^2$. Add these squared sums and the
absolute values of all equality and inequality multipliers to get
$C$. With $a$ the coefficient of the unit moment and $b$ the sum of
absolute values of the other coefficients, the ten tests give
$$
 5\cdot10^8(a+11b)+2000C<0,
$$
contradicting $a+11b\ge-2000\varepsilon C$.
