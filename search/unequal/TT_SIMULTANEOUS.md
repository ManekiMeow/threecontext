# Varying both overlap channels at once

Use the [disk theorem](TT_DISKS.md) notation for two positive
tens and an arbitrary third size. The following reduction applies
in all dimensions and over both fields. Write
$$
s=\sqrt p,\quad t=\sqrt q,\qquad
\delta_i=1-9p_i,\quad\epsilon_j=1-9q_j .
$$
Choose either the full matrices $T=A^*B,\ K=A^*CB$ or their real
parts **together**. Put
$$
F=2K-T,\quad D=T+2K-3st^*,\quad d=\|D\|_F,\quad
f=\sigma_{\min}(F).
$$
All the signed identities of the [reflection argument](TT_SIGN_RANK.md)
hold in both cases. In particular $0<d\le f$ and
$\|F\|_F^2=9+d^2$.

Let $H$ be the adjacency matrix between the tens in any triangle-free
extension. Form $L$ by allowing **both** changes independently as follows.

* At $H_{ij}=1$ let $L_{ij}$ belong to the closed complex disk
  with diameter joining $1$ to $T_{ij}/(3s_it_j)$.
* At $H_{ij}=0$ let $1-L_{ij}$ belong to the closed complex disk
  with diameter joining $1$ to $2K_{ij}/(3s_it_j)$.

## Exact criterion and a margin

Write $|D|$ for the matrix of entrywise magnitudes and $\|\cdot\|$
for the operator norm. The least singular values of $L$, $J-L$
and the compression of $L$ to $\mathbf1^\perp$ on both sides
are all at least
$$
\boxed{\tfrac32(f-\|\,|D|\,\|).}
$$
This is positive unless $f=d$ and $|D|$ has rank one.

Some admissible $L$ makes one of these matrices singular **if and
only if** there is a unit vector $v$ with
$$
v\perp t,\qquad \|Fv\|=d,\qquad
|D_{ij}|=|(Fv)_i|\,|v_j|\quad\text{for all }i,j. \tag{1}
$$
In this case a single choice makes all three singular. Moreover
$$
\boxed{f=d,\qquad |D_{ij}|^2=d^2\delta_i\epsilon_j.} \tag{2}
$$
For $d<1$ these two conditions already suffice. At $d=1$ the other
requirement in (1) is that some $v\perp t$ simultaneously satisfy
$|v_j|^2=\epsilon_j$ and $|(Fv)_i|^2=\delta_i$.

For either field, when using the **real parts** for the disks, a
failure forces both original channels $T,K$ to be real and imposes
two additional restrictions.

1. Each of the lists $(\sqrt{p_i\delta_i})_i$ and
   $(\sqrt{q_j\epsilon_j})_j$ has a partition into two parts of
   equal sum.
2. At least one of the lists has two such partitions, distinct
   even up to interchange of the parts.

These necessary arithmetic conditions also apply to real overlap
matrices when using complex perturbations. No claim is made that
a realization satisfying the exceptional conditions exists.

## Proof

Let $S=\operatorname{diag}(s), W=\operatorname{diag}(t)$ and
$G=F-3S(J-2L)W$. The two disk conditions are exactly
$|G_{ij}|\le|D_{ij}|$ at every entry. Thus
$$
\|G\|\le\|\,|D|\,\|\le\|D\|_F=d.
$$
Now $6SLW=3st^*-F+G$ and $6S(J-L)W=3st^*+F-G$.
The unperturbed terms $3st^*\pm F$ have least singular value at
least $f$ since $Ft=s$, $F^*s=t$ and they have state singular
values four or two. Use $6\|S\|\|W\|\le2/3$ to obtain the claimed
margin. For the compression take $x\perp\mathbf1$, $v=W^{-1}x$.
Then $v\perp t$ and
$$
6\|S\|\|(I-J/10)Lx\|\ge6\|(I-ss^*)SLx\|
=\|(I-ss^*)(F-G)v\|\ge(f-\|\,|D|\,\|)\|v\|,
$$
giving the same bound.

As in [the boundary case](TT_DISKS.md#a-boundary-case-of-the-reflection-inequality),
any failure gives a unit vector $v\perp t$ with $Gv=Fv$ and
$\|G\|_F=\|Fv\|=d$. Hence $G=(Fv)v^*$ and $|G|=|D|$. Conversely
given (1), this $G$ is allowed and gives $LWv=(J-L)Wv=0$.
Here $Wv$ has sum zero.

The entire trace $1-d^2$ of $I-F^*F$ occurs at $v$.
Therefore, with $u=Fv/d$,
$$
I-F^*F=(1-d^2)vv^*,\qquad I-FF^*=(1-d^2)uu^*.
$$
Since $|D_{ij}|=d|u_i||v_j|$,
$\|F_i\|^2=9p_i+\|D_i\|^2$ gives $|u_i|^2=\delta_i$ and similarly
$|v_j|^2=\epsilon_j$. This proves (2). For $f=d<1$ take the
unit minimizing vector $v$, necessarily perpendicular to $t$.
Both rank-one identities hold again by trace. If (2) holds,
the row and column identities recover the required moduli on
dividing by $1-d^2$, proving (1).

## Balanced partitions and a rank-one reduction

Set $Z=3S(J-2H)W$. For real $T,K$ under (2), express
$$
D_{ij}=d\sqrt{\delta_i\epsilon_j}\,\xi_{ij},
\qquad \xi_{ij}\in\{-1,1\}.
$$
Both deficit lists are strictly positive. Indeed a zero row deficit
gives $F_i=Z_i$ in the [sign proof](TT_SIGN_RANK.md), so its
neighbor mass is $1/3$. This is impossible by the positive combined
deficit of any three columns and the cap on every column. The
column argument is the same. Therefore $Dt=0$ supplies a balanced
partition on the columns for each row and $D^*s=0$ does so on
the rows for each column.

In fact if real parts were taken, the original channels were
already real. Write $F+iY$ for the original reflection compression.
At $d=1$, $F$ is orthogonal and hence $Y=0$ by contraction. For
$d<1$ take $u,v$ real in the two rank-one defect identities.
Applying contraction to real vectors in $v^\perp$ and the adjoint
to real vectors in $u^\perp$ gives $Y=cuv^\top$ for real $c$.
By disjoint support the imaginary part of the original $D$ is
$c\,\operatorname{diag}(u)(J-2H)\operatorname{diag}(v)$.
This matrix kills $t$. But all $u_i$ and $t_j$ are nonzero and
$J-2H$ is [invertible](TT_SIGN_RANK.md). Hence $c=0$.
Disjoint support now gives the assertion for both channels.

If either partition is unique, $D$ has rank one, since the sign
vectors on that side can only differ by an overall sign. At $d=1$
this is impossible. Indeed $DF^*=I+2TF^*-3ss^*$ is Hermitian by
[the unitary endpoint calculation](TT_UNITARY.md). A rank-one
Hermitian matrix of Frobenius norm one has eigenvalue $1$ or $-1$.
Thus $F-D$ or $F+D$ is singular. Both maps are invertible since
they preserve the state and off the state equal $-2T$ and $4K$,
respectively, both invertible by [the disk theorem](TT_DISKS.md).

For $d<1$ the minimizing singular vectors $u,v$ in the proof
above can be taken real. They already encode balanced partitions
by their moduli and state orthogonality. Consequently if both
partitions are unique, $D=\pm d\,uv^\top$. This again contradicts
invertibility of $F\pm D$. That invertibility holds also when real
parts were taken, because the disk theorem allows deleting the
entire imaginary part separately in each channel.

There is more structure if exactly the column-side partition is
unique. Write $D=d\,a v^\top$ with $a_i=\eta_i u_i$ for
$\eta_i\in\{-1,1\}$. Since the channels are real, the
[frame identity](TT_TRANSFER.md#a-trace-budget-with-a-matrix-identity)
gives $(SB)^*SB=I-F^\top F+D^\top D=vv^\top$, where $S$ here is
the frame defect from that identity. Thus there are exactly
[seven common trine planes](TT_TRANSFER.md#consequences).
In row $i$ let $N_i$ be the contacts in $H$,
$k_i=|N_i|$, $m_i=\sum_{N_i}q_j$, $\rho_i=\sum_{N_i}\epsilon_j$.
Then
$$
p_i(9m_i-3)=
\begin{cases}
d^2\delta_i \rho_i & \eta_i=1,\\
-d^2\delta_i(1-\rho_i) & \eta_i=-1.
\end{cases}
$$
Indeed $(1-3m_i)s_i=d\eta_i u_i\sum_{N_i}v_jt_j$ from the
contacts, while $Fv=du$ and $F=Z+(J-2H)\odot D$ give
$-6s_i\sum_{N_i}v_jt_j=d u_i[1-\eta_i(1-2\rho_i)]$.
By the same strict mass comparison, $\eta_i=1$ is equivalent to
$k_i\ge4$. Neither sign class is empty by invertibility of $F\pm D$.
As $s^\top u=s^\top a=0$, the row weights
$\sqrt{p_i\delta_i}$ therefore balance **separately on the degrees
at most three and at least four**. The reversed statement follows
by exchange.

## Reconstructing the third event projections

Still assume failure for the real-part disks and uniqueness of
the column-side partition. Then the **entire Gram matrix is real**
in the state phase. More precisely, for each unit third event $g$
write $z=\psi^*g>0$, $x=A^*g$, $y=B^*g$. The list
$J_g=\operatorname{supp}y$ of its actual contacts in $B$ alone
determines both $x/z$ and $y/z$ from the two-ten data above.

Indeed, with the same frame defect $S$, the identity
$(SB)^*SB=vv^\top$ gives $B^*Sg=vr$ for some scalar $r$.
On the other hand
$$
B^*Sg=y+2T^\top x-3tz.
$$
On $J_g$ the middle term vanishes by triangle freedom, so
$y_j=3t_jz+v_jr$ there. Since $t^\top y=z$,
$$
\frac rz=\frac{1-3\sum_{j\in J_g}q_j}
                 {\sum_{j\in J_g}t_jv_j}.
$$
The numerator is nonzero by the strict mass comparison, so the
denominator cannot vanish either. This determines $y/z$ over the
reals.

For $R=2C-I$ we have $RAw=BF^\top w$ whenever $w\perp u$,
since $F^\top=B^*RA$ preserves norms there. As $Rg=g$, this
implies $x=Fy+u\beta$ for some scalar $\beta$. Take an index $i$
with $(Ty)_i\ne0$, which exists since $s^\top Ty=z$.
Triangle freedom forces $x_i=0$. Thus
$$
\frac{\beta}{z}=-\frac{(Fy)_i}{u_i z}
$$
is defined and real, giving the second reconstruction. In
particular, the ratios $(Fy)_i/u_i$ must agree on the entire
support of $Ty$. The reconstructed projections and the real
overlaps $T$ give a real Gram matrix, hence a real realization
of the same rank.

Repeated lists in $B$ can be merged while preserving $T,K$.
Within each class replace the events by the single unit vector
$\sum_g z_g g/\sqrt{\sum_g z_g^2}$. Its state amplitude is the
square root in the denominator, so the state stays in the third
span. The normalized projections are unchanged by this replacement,
preserving all contacts and the class contribution $\sum_g x_g y_g^*$
to $K$.
