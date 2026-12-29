# The endpoint of a unitary reflection between tens

**Theorem.** Take any positive three-context GHZ realization with
two tens $A,B$ and third context of arbitrary size, over either field.
Use the full isometries of the tens and the full third projection $C$.
Set
$$
T=A^*B,\qquad K=A^*CB,\qquad F=2K-T,\qquad d^2=\|F\|_F^2-9.
$$
Suppose $d=1$, equivalently $F$ is unitary. Use actual nonzero
contacts. Merge repeated third events having identical neighborhoods
in one ten. Such events have identical neighborhoods in both tens.
Then:

* In each of the six directions the lists of neighbors form an
  antichain. In fact for each pair of distinct events of any one
  context the two directed sums of length-three overlap products
  through the other contexts have strictly positive real parts,
  in the positive state phase.
* On either ten form the graph whose edges are the two-element
  lists of third events. **This graph is triangle-free.**
* Every degree is at least two. Between the tens every degree is
  at most seven. At degree seven the event has exactly two neighbors
  in the third context, each seeing a different pair of the missed
  triple in the opposite ten.

The degree and antichain consequences also hold after any
triangle-free extension of the merged graph. The endpoint itself
is not excluded here.

## A Hermitian matrix with one positive direction

Write $s=\sqrt p=A^*\psi,t=\sqrt q=B^*\psi$ in the state phase,
and $D=T+2K-3st^*$. Recall $Dt=D^*s=0$,
$\|D\|_F=1$ and $\|D_i\|^2=\delta_i=1-9p_i$ for each row $i$
by [the reflection identities](TT_DISKS.md#a-boundary-case-of-the-reflection-inequality).
Write $R=2C-I$. Since $F$ is unitary, $RB=AF$ and $RA=BF^*$.
Thus
$$
Y=TF^*=A^*RA
$$
is Hermitian and $Ys=s$. It is strictly negative on $s^\perp$.
Indeed $DF^*=I+2Y-3ss^*$ has norm at most one, so all off-state
eigenvalues of $Y$ are nonpositive. None vanish by
[invertibility of $T$](TT_DISKS.md).
Set $Q_i=\sum_j|T_{ij}|^2>0$. By disjoint support of $T,K$,
$$
Y_{ii}=-Q_i,\qquad Y^2=TT^*,\qquad
TK^*=KT^*=(Y+Y^2)/2,\qquad
DD^*=I+4(Y+Y^2)-9ss^*. \tag{1}
$$

For $i\ne k$ the real part of $8(TK^*)_{ik}$ is at least
$9s_i s_k-\sqrt{\delta_i\delta_k}>0$. Indeed
$\delta_i+\delta_k<1$ by the positive combined deficit of any three
other rows, as in [the disk proof](TT_DISKS.md#the-contradiction).
These entries and their adjoints are precisely the two directed
length-three sums from $A_i$ to $A_k$. The same holds in $B$.

## The third lists

For a third event $c$ of unit vector $g_c$, let $x=A^*g_c$,
$y=B^*g_c$, $I_c=\operatorname{supp}x$, $J_c=\operatorname{supp}y$.
Then $x=Fy$, and by triangle freedom
$$
(Yx)_{I_c}=(Ty)_{I_c}=0 .
$$
Thus $Y[I_c,I_c]$ is negative semidefinite with kernel exactly
the line through $x_{I_c}$. Indeed no two-dimensional subspace can
be nonnegative for $Y$, since it would meet $s^\perp$. In particular
$I_c$ is not a singleton by (1).

If two such lists are nested, both vectors are isotropic on the
larger list, hence proportional by this kernel property. So both
lists agree, and the same is true on the other side by $x=Fy$.
Repeated lists can be merged by summing the state-weighted vectors
and normalizing. This preserves $T,K$ since $x,y$ for each original
event scale with its state amplitude within this class, and the
new squared amplitude is the sum of the old ones.

For distinct events after merging, normalize their $x,x'$ to have
state product one. Then $x-x'\in s^\perp$ is nonzero and both are
isotropic, so $\operatorname{Re}(x^*Yx')>0$. This gives the two
remaining directed path sums up to positive factors, since
$x^*Yx'=x^*Ty'$ and the opposite order uses the adjoint.
Such paths force incomparability of the lists in every direction
even after adding edges. For instance a path from $i$ to $k$
starting at a neighbor of $i$ requires that neighbor to miss $k$.

## Three two-element lists would force disjoint neighborhoods

Suppose third events on $A$ have the three lists $\{1,2\}$,
$\{2,3\}$, $\{1,3\}$. Write $U=\{1,2,3\}$. Equation (1) and the
two-by-two kernels give $|Y_{ik}|^2=Q_iQ_k$ on all pairs in $U$.
The three corresponding vectors $x$ are independent on $U$.
Indeed each is mapped by $Y[U,U]$ to the remaining coordinate.
None can map to zero, since otherwise this principal block would
be negative semidefinite with a simple kernel, impossible for
three nonproportional isotropic vectors.

Write $N_i$ for the contacts of $A_i$ in $B$. Each column in $B$
belongs to at most one $N_i$ for $i\in U$. Otherwise each of
the three lists meets a row touching this column. The three
vectors $y=F^*x$ therefore vanish there by triangle freedom.
By independence the column of $F$ vanishes on $U$, impossible at
a contact.

At least one column lies outside all three lists $N_i$. Indeed for
a pair $i,k$ in $U$, $F^*x$ vanishes on $N_i\cup N_k$ for its
two-element support vector $x$. Hence rows $i,k$ of $F$ are
proportional there with magnitude ratio
$|x_k/x_i|=\sqrt{Q_i/Q_k}$. On $N_i$ the squared norm of row $i$
is $Q_i$, so the squared norm of row $k$ is $Q_k$ there as well.
Consequently the inner product of rows $i,k$ on $N_i\cup N_k$
has magnitude $2\sqrt{Q_iQ_k}$, whereas the contribution on the
third list has magnitude at most $\sqrt{Q_iQ_k}$ by the same norm
calculation. Orthogonality needs a remaining column. Thus for
$m_i=\sum_{j\in N_i}q_j$,
$$
\sum_{i\in U}m_i<0.973,\qquad Q_i m_i\ge p_i, \tag{2}
$$
using [the probability floor](TT_HIGH_STRICT.md) and Cauchy in
the state equation.

## The three disjoint lists cannot fit

All sums in the rest of the proof are over $U$ unless indicated.
Put $a=\sum p_i\ge2/9$ by the cap on the other seven rows.
By disjointness and (1), $M=DD^*+9ss^*$ has diagonal one and
$M_{ik}=4Y_{ik}$ on distinct indices in $U$. In particular
$16Q_iQ_k\le1$. Squaring $|M_{ik}-9s_i s_k|\le\sqrt{\delta_i\delta_k}$
gives
$$
18s_is_k\operatorname{Re} M_{ik}
\ge 16Q_iQ_k+9p_i+9p_k-1.
$$
Now $s^*D=0$, so
$$
3a-9a^2-\tfrac13+\tfrac{16}{9}\sum_{i<k} Q_iQ_k
\le \left\|\sum_i s_iD_i\right\|^2
\le(1-a)(9a-2).
$$
The lower bound expands the square using the previous inequality
and the diagonal $\delta_i$. The upper bound uses the complementary
rows of $D$ and Cauchy. Equivalently
$$
16\sum_{i<k}Q_iQ_k\le72a-15 . \tag{3}
$$

If $a\le0.238$, the sum of $\sqrt{p_i p_k}$ over the three pairs
is at least $a-0.029$. Indeed its shortfall from $a$ is half
the sum of squared pair differences of the $s_i$, at most
$(1/3-\sqrt{0.027})^2<0.029$. By (2) and Cauchy,
$$
16\sum_{i<k} Q_iQ_k
\ge \frac{16\left(\sum_{i<k}\sqrt{p_i p_k}\right)^2}{\sum_{i<k}m_i m_k}
\ge \frac{48(a-0.029)^2}{0.973^2}>72a-15 .
$$
For the last comparison the gap decreases up to $0.238$
and is positive there.

If $a\ge0.238$, set $w_i=1/(4Q_i)$. Then $w_iw_k\ge1$ and
$\sum p_iw_i\le\sum m_i/4<0.973/4$.
Using $\log z\le z-1$ and $p_i\le1/9$ gives
$$
0.973/4-a > \sum_i p_i\log w_i
=\tfrac12\sum_{\{i,k,l\}=U,\ i<k}(a-2p_l)\log(w_iw_k)
\ge \tfrac12(a-2/9)\left(3-16\sum_{i<k}Q_iQ_k\right).
$$
Hence $a<0.973/4$ and
$$
16\sum_{i<k}Q_iQ_k
>3-\frac{2(0.973/4-a)}{a-2/9}>72a-15 .
$$
Again the gap is positive at $0.238$, now increasing up to $0.973/4$
by differentiation. Both ranges contradict (3), proving triangle
freedom of the two-element lists.

## Degrees

A singleton list would force a reciprocal singleton by
incomparability. This is impossible in the third context by the
one-by-one principal block argument, and between the tens by the
[upper cosine bound](TT_PRINCIPAL_TOP.md) since a reciprocal singleton
would be a separate component. Thus all degrees are at least two.

At an event of one ten, the lists of its third neighbors in the
opposite ten are distinct incomparable subsets of the positions
it misses. So it must miss at least three. At exactly three the
only possibilities are two or three distinct pairs, and the triangle
obstruction leaves exactly two. This still holds in extensions,
since a two-element list in an extension must already have been
a two-element list.
