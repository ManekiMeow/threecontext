# The minimal singleton count at thirteen labels requires dimension at least eighteen

Work with the thirteen-label hypothesis of the [omission bound](parity_omissions.md).
Write $P,Q,S$ for the sums of triple, quintuple and singleton
classes. Then $P+2Q=9I/2$ and $S=Q-I/2$. Let $d$ be the ambient
dimension and $q,s$ the traces of $Q,S$. Since $Q$ is invertible,
$q\ge d$ and hence $s\ge d/2$. We study equality.

**Claim.** If $s=d/2$, there is a label without any singleton, and
some other label has singleton projection of rank one, then $d\ge18$.
In particular, given [the seven-label result](parity13_singletons.md), equality in
$s\ge d/2$ is impossible below dimension eighteen.

## Three decompositions on a space of half the dimension

Fix a label without singletons. For disjoint quintuples $A,B$ write
$C$ for the complementary triple. Let $Q_A,Q_B,P_C,S_j$ be the
corresponding classes. The weighted identity and the resolution
at $j\in C$ give
$$
 Q_A P_C Q_B=Q_A S_j Q_B=\tfrac12Q_A Q_B. \tag{1}
$$
Therefore the quintuples containing the fixed label sum to a projection
$L$, and those omitting it sum to another projection $M$. The ranges
span the space, and their dimensions sum to $q=d$, so have zero
intersection. In the two-projection decomposition the eigenvalues
of $Q=L+M$ are ones and pairs $1\pm c$ with $0<c\le1/2$, since
$Q\succeq I/2$. At least $d-s=d/2$ eigenvalues equal $1/2$ because
$\operatorname{rank}S\le s$. Thus all planes have $c=1/2$ and
there are no other sectors.

We can write the ambient space as $\mathbb C^2\otimes U$ with
$\dim U=m=d/2$, where $L,M,S$ are the projections onto the lines
$$
 x=(\sqrt3,1)/2,\qquad y=(\sqrt3,-1)/2,\qquad z=(1,0),
$$
respectively, tensored with $U$. In particular $S$ is a projection,
so its summands are mutually orthogonal. We obtain three resolutions
on $U$ into projections $X_A,Y_B,Z_j$ via
$$
 Q_A=xx^*\otimes X_A,\qquad Q_B=yy^*\otimes Y_B,
 \qquad S_j=zz^*\otimes Z_j,
$$
where $A$ belongs to the first group and $B$ to the second.
Write $X(j),Y(j)$ for the sums over masks containing $j$ in these
resolutions. For each $j$ the three projections $X(j),Y(j),Z_j$
are pairwise orthogonal, since the corresponding lines are pairwise
nonorthogonal. If $A\cap B\ne\varnothing$, $X_A Y_B=0$. Otherwise
(1) gives
$$
 X_A Z_j Y_B=\tfrac13 X_A Y_B \qquad (j\in C). \tag{2}
$$

## The overlaps are at most two thirds

Take unit vectors $f\in\operatorname{ran}X_A$, $g\in\operatorname{ran}Y_B$
for disjoint $A,B$, and set $a=x\otimes f$, $b=y\otimes g$.
Let $E=\sum_{j\in C}S_j$. This is a projection orthogonal to $P_C$.
Putting $w=\langle f,g\rangle$, (1) gives
$$
 \langle a,Eb\rangle=3w/4,\quad
 \langle a,P_C b\rangle=w/4,\quad
 \langle a,(I-E-P_C)b\rangle=-w/2.
$$
The absolute values for any orthogonal resolution sum to at most
one by Cauchy–Schwarz. Thus $|w|\le2/3$.

## A rank-one singleton

Fix $j$ with $Z_j=hh^*$ for a unit vector $h$.
Let $D=I-X(j)-Y(j)$ on $U$, so $Dh=h$. Consider
$A,B$ omitting $j$. For any $f\in\operatorname{ran}X_A$,
$$
 \|Df\|^2=3|\langle h,f\rangle|^2. \tag{3}
$$
Indeed $Df=(I-Y(j))f$. Inserting the $Y_B$ resolution in
$\langle f,Z_j f\rangle$ on the right, terms with $j\in B$
vanish, as do terms with $B$ intersecting $A$, since $Y_B f=0$.
The others give one third of the indicated squared norm by (2).
The corresponding result holds with $X$ and $Y$ exchanged.

Consequently $D\operatorname{ran} X_A$ is zero or a line, and each
nonzero such line has unit vectors with overlap $1/\sqrt3$ in
modulus with $h$. The same holds for $D\operatorname{ran}Y_B$.
Any two lines from opposite lists are perpendicular or equal.
Indeed $\langle Df,Dg\rangle=\langle f,g\rangle$ for
$f,g$ in the two ranges, since $A,B$ omit $j$. For intersecting
masks this vanishes, and otherwise by (2) and (3) it attains
Cauchy–Schwarz in modulus.

Each list spans $\operatorname{ran}D$, so the distinct lines in each
are the same orthonormal basis of that space. Every basis line sees
squared overlap $1/3$ with $h$, so $D$ has rank three.

Fix a unit basis vector $v$ on one of the three lines. Let
$\mathcal A_v$ consist of the masks with $X_A v\ne0$, and similarly
define $\mathcal B_v$. They all omit $j$. For every such pair of masks,
$$
 |\langle X_A v,Y_B v\rangle|
    =\|X_A v\|^2\|Y_B v\|^2 ,
$$
since $DX_A v=\|X_A v\|^2 v$ and similarly for $B$.
The overlap bound on the normalized vectors gives
$\|X_A v\|^2\|Y_B v\|^2\le4/9$. These products sum to one over
the two lists. There must be at least three pairs, hence at least
four masks in total.

Distinct lines use disjoint lists on each side. Thus the quintuples
omitting $j$ must together have rank at least $3\cdot4=12$ on $U$.
Their actual total rank is
$$
 2m-\operatorname{rank} X(j)-\operatorname{rank} Y(j)=m+3 .
$$
Hence $m\ge9$, as asserted. For the consequence below dimension
eighteen, at most eight singleton ranks distributed over at least
seven labels guarantee both a missing label and a rank-one label.
$\square$

At $d=18$ every simple label would require equality in this count.
The [analysis of that equality](parity13_eighteen.md) excludes this
case too. Since $d$ is even, $s=d/2$ now requires $d\ge20$.
