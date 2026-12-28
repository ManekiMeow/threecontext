# Both projected neighbor lists in one frame test

[Optional rows](review_joint_frame.py) · [Direct checks](review_joint_frame_control.py)

This extends the first [defect comparison](JOINT_REVIEW_DEFECT.md)
to two six-column matrices without adding coordinates. The argument
holds over both fields and in every dimension. The implementation uses
the [simplex energies](JOINT_SIMPLEX_ENERGY.md) for a maximal
triangle-free extension. No exclusion is claimed from the rows alone.

## Two positive matrices

Use the notation of the defect comparison. For $i\in A$ with $m$
neighbors $L$ in $B$, write $U_j=(f_j,P_jf_i)$, and
$U=\sum_{j\in L}U_j=(R,V)$. For any two-column argument $Y$ let

$$
D(Y)=\big((B-J)Y,\ (A-J)Y,\ (C-J)Y\big).
$$

Take the real part of each Hermitian Gram **after** multiplication.
The first matrix is

$$
G=100\sum_{\{j,k\}\subseteq L}
  \operatorname{Re}\big[D(U_j-U_k)^*D(U_j-U_k)\big]\succeq 0 .
$$

Write $G_{XY}$ for the two-by-two subblocks, indexed by $X,Y\in\{B,A,C\}$.
The second matrix has blocks

$$
K_{XY}=(H[X=Y]-20)G_{XY}.
$$

Here $20(A+B+C-3J)\preceq H I$ by the
[frame bound](JOINT_SPECTRAL.md#global-sums-and-frame-bounds).
Use $H=41$ for $(10,10,11)$ and $H=60$ for the H33 controls.
For any $v_X$ in the range of $X-J$,

$$
20\Big\|\sum_X v_X\Big\|^2\le H\sum_X\|v_X\|^2 ,
$$

since the map summing these vectors times its adjoint is $A+B+C-3J$.
Apply this to linear combinations of the corresponding column pairs
in each summand to get $K\succeq 0$.

Compressing $G$ by the block column $(-I,2I,2I)^\top$ gives
$C_{S^2}$ from the first defect comparison, since $S=-(B-J)+2(A-J)+2(C-J)$
on $B$. The complementary trace and outside-list tests from that note
are separate conditions.

## Obtaining the entries

Keep $T=100\operatorname{Re}(U^*U)$ and put
$T_{XY}=100\operatorname{Re}(U^*XYU)$ for full context projections.
Let $E_D,D_D$ denote sums of the simplex $E_G,D_G$ over all actual
groups in context $D$, including the singleton $i$ in $A$. Exclude
the remainder. For $D\in\{A,C\}$,

$$
Q_D=\sum_{j\in L}\operatorname{Re}(U_j^*D U_j)=
\begin{pmatrix} E_D&D_D\\ D_D&Z_D\end{pmatrix}.
$$

Indeed both columns in slot $j$ lie along $g_j$. Projection weights
its Gram by $q_D(j)=\|Dg_j\|^2$, which equals the sum of
$\lambda_{jG}$ in that context. Groups of multiplicity zero contribute
nothing. The unweighted entries are $p_j,\operatorname{Re}(f_j^*f_i)$
and $p_i|g_j^*g_i|^2$. The implementation reads $10m E_G$, $10D_G$
and $10Z_D$, and builds $100mQ_D$.

First omit $J$ from the three projections. By the pair-difference identity
the resulting blocks $\widetilde G$ are

$$
\begin{aligned}
\widetilde G_{BB}&=(m-1)T,\\
\widetilde G_{BD}&=\widetilde G_{DD}=100mQ_D-T_{DD}
\qquad (D=A,C),\\
\widetilde G_{AC}&=-T_{AC}.
\end{aligned}
$$

The first line uses orthogonality of the different slots. The second
uses $BU_j=U_j$ and $D^2=D$. The third uses $Ag_j\perp Cg_j$
at every $j$ by triangle freedom. Fill the opposite blocks by transpose.
With the zero-based [incidence](JOINT_INCIDENCE.md) indices
$I=(1,3)$ and $I'=(5,7)$, the four totals $T,T_{AA},T_{CC},T_{AC}$ are
$\mathcal T[I,I],\mathcal A[I,I],\mathcal T[I',I'],\mathcal A[I,I']$
respectively.

Finally subtract $mW-P$ from **every** block, with $W,P$ as in
the [defect comparison](JOINT_REVIEW_DEFECT.md). This follows from
$(X-J)(Y-J)=XY-J$. Average with the ordered degree indicator.
Singletons give the zero matrix and are skipped.

## Checks

Call `review_joint_frame.apply(s, base)` with the return value of
`joint_simplex.apply(s)` after installing the incidence, covariance,
rectangle, path and simplex-energy families, including $Z_D$ and
the mixed rectangle moment. The second argument is optional.

Run `python3 -B -S review_joint_frame_control.py`. On the
[formal complex input](review_joint.py), 1,080 entries agree
with projections of explicit pair differences. This indefinite input
tests identities only. On H33 and its two labelled refinements,
6, 22 and 52 blocks respectively pass exact PSD checks and the
compressions agree with the corresponding defect matrices.
