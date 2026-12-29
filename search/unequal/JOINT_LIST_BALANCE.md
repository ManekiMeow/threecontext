# A degree-sensitive list inequality without mixed quotient entries

[Assembler](joint_list_balance.py) · [Direct check](control_list_balance.py)

This alternative to [degree-stratified variance](JOINT_LIST_VARIANCE.md)
works even when the small numerical model omits the quotient matrices.
It uses only the incidence and marked-pair tables. Each root size adds
one matrix of order 14 and a scalar test of the same matrix. Both fields
and all dimensions are allowed.

## A sum of three positive terms

Fix physical order $A,B,C$ of sizes $a,b,c$. Put $P=I-A$, $J=\psi\psi^*$,
$E=I-J$, and write $G$ for the real part of a Hermitian Gram. For any
arrays of columns $X_i$ indexed by $i\in A$, decompose
$$
E\sum_i X_i = Y+M .
$$
Choose any array $Z$ of the same width in the range of $A$.
Then for every $k>0$ the following matrix is positive semidefinite.
$$
\begin{aligned}
 &ka\sum_i G(PX_i)-(k+1)G(PY)+G(kM-Y+kZ)\\
 &=k\sum_{i<j}G(P(X_i-X_j))+k(k+1)G(PM)+G(A(kM-Y)+kZ).
\end{aligned}
$$
Indeed $PE=P$ and $PZ=0$. Expanding the differences gives
$a\sum_iG(PX_i)-G(P(Y+M))$. The mixed products of $PY$ and $PM$ then
agree on the two sides. This identity allows a known projected total
$PY$ to be used even if products with a second projected total $PM$
are unavailable.

## The two extra columns

An equivalent form of the matrix uses the Gram
$$
V=a\sum_i G(P(X_i-Y/a)).
$$
The first twelve columns of our test will use $kV+G(kM-AY+kZ)$.
Indeed $V=\sum_{i<j}G(P(X_i-X_j))+G(PM)$, and
$P(kM-AY+kZ)=kPM$. This recovers the preceding identity.

Append two columns $U$ to the second Gram, with zeros in the
corresponding positions of $V$. When these columns are the two
nonzero vectors of $Y$, this permits adding arbitrary linear combinations
of them to $kM-AY+kZ$ inside the square. For example, adding back
$Y$ gives $kV+G(kM+PY+kZ)$. Dividing by $k$ gives the correction
$G(\lambda PY+\lambda^{-1}(M+Z))$ with $\lambda=1/\sqrt{k}$.

## The columns used

Let $n_i,m_i$ be the two neighbor sums of weighted event vectors,
$r_i=d_B(i)-4$, $s_i=d_C(i)-4$. Take
$$
X_i=(n_i,m_i,CBf_i,BCf_i,Bf_i,Cf_i,
       r_i Bf_i,r_i Cf_i,s_i Bf_i,s_i Cf_i,0,0).
$$
For $D\ne T$ define $W_{DT}=\sum_{j\in D}(d_T(j)-4)Ef_j$.
This notation omits the factor ten used in [the mean tests](JOINT_LIST_MEANS.md).
Counting neighbors from the opposite end and using $E\psi=0$, take

* $Y$ supported on columns 1 and 2, with vectors $W_{BA},W_{CA}$,
* $M$ supported on columns 7 through 10, with vectors
  $BW_{AB},CW_{AB},BW_{AC},CW_{AC}$,
* $Z$ supported on columns 11 and 12, with vectors $W_{AB},W_{AC}$.

Append $U=(W_{BA},W_{CA})$ as prescribed above.
All four unweighted transfers in columns 3 through 6 sum to $\psi$
before centering. Columns 11 and 12 let the test choose corrections
in the root span independently of the coefficients on all other columns.

Use $k=3$ and average the displayed matrix with scale 100 after forming
the products. The scalar direction is
$(3,3,2,2,0,0,-3,-2,-2,-3,1,1,0,0)$, yielding the same transfer weights
$20-3d_B-2d_C,20-2d_B-3d_C$ as in the previous stratified test.
In fact the first two terms on the right, divided by $k$, give precisely
the stratified matrix on the corresponding combinations plus
$kG(PM)$. The final term adds another positive matrix. The benefit in
a reduced numerical model is that the left side uses **no quotient
coordinates at all**.

## Coefficients from the existing moments

The first term uses the incidence indices $(1,2,7,8,3,4,3,4,3,4)$
in zero-based order. Multiply $\mathcal T_d-\mathcal A_d$ by
$ka^2$ and both weights at the root degree $d$.

The two-by-two block involving only $Y$ adds
$(k+1)G(AY)-kG(Y)$. On a same-source pair use the ordinary centered
product and the product after projecting onto $A$. On the diagonal
these are $10t-t^2$ and $10tq_A-t^2$ at scale 100. For the two different
sources use order $(B,C,A)$, where the projection onto $A$ is a
shared projection. For all products within $(M,Z)$ both sources are
in $A$, so all projections onto $B,C$ appear on the two-mark Gram.
On repeated marks the two different projections are orthogonal
before centering.

For the mixed products with $Y$ there is no projection onto $A$
in the last Gram on the left. For $j\in B,i\in A$ the three needed
uncentered products pair $f_j$ with $f_i,Bf_i,Cf_i$. The first two
are equal because $Bf_j=f_j$. The third is a shared projection onto
$C$ in the order $(A,B,C)$. Exchange $B,C$ for the other list.
For each product subtract $t_it_j$ at scale 100 to center. Multiply
by the two degree weights and the sample multiplicity, which is the
source size on a repeated mark, $n(n-1)$ for distinct marks of one
source, and the product of the two sizes for different sources.
For the appended $U$, use $G(Y)$ on the diagonal block and
$-G(AY)$ against the first two list columns. Against $k(M+Z)$,
use the same ordinary or shared projection products with the opposite
sign to the terms from $-Y$. All remaining products with $U$ vanish.

## Verification

Run `python3 -B -S control_list_balance.py` with assertions. The check
uses the two explicit Grams $kV$ and $G(kM-AY+kZ,U)$. It compares all
392 entries on the formal complex input without asserting positivity.
On H33 and its splits there are 1,372 entry comparisons and seven
integer PSD checks.

At scale 100, dividing the scalar by $k=3$ gives the following values
on the [two archived points](JOINT_LIST_VARIANCE.md#reusing-the-rejected-points).

| Point | Root ten | Root eleven |
|---|---:|---:|
| YZ | −261.17 | −249.08 |
| XYZ | −310.09 | −209.02 |

No change of mixed quotient coordinates alone can remove any of these
four violations. Changing the other variables remains possible.

Use `--balance` for the two matrices and scalar rows in a directional
proposal or its replay. The tests require no other list options.
