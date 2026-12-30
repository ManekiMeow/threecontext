# Thirteen labels require at least seven labels carrying singletons

**Theorem.** Under the hypotheses of the [omission
bound](parity_omissions.md) with $n=13$ and $d>0$, at least seven
different labels must carry singleton classes. The proof is analytic.

## Class types

Suppose seven labels have no singletons. Fix seven such labels $R$
and call the other six $J$. Write $S,P,Q$ for the sums of singleton,
triple and quintuple classes, respectively. By the omission bound
these are all the classes. The thirteen resolutions and the cover sum
give
$$
 P+2Q=\tfrac92 I,\qquad S=Q-\tfrac12 I. \tag{1}
$$
Call a triple class of type $A,B,C,D$ according as it has $0,1,2,3$
labels in $R$. Write $X,Y$ for the quintuple types with $3,4$ labels
in $R$, respectively. A type letter also denotes the sum of its
projections. Lower-case letters denote traces, so $x=\operatorname{tr} X$.

For disjoint quintuple sets $F,G$ let $H$ be the complementary triple.
Write $Q_F,Q_G,P_H$ for the classes and $S_j$ for the singleton at
label $j$. Sandwiching (1), and then the resolution for each $j\in H$,
gives
$$
 Q_F P_H Q_G=Q_F S_j Q_G=\tfrac12 Q_F Q_G. \tag{2}
$$
Hence a nonzero product requires $H\subseteq J$, so $F,G$ partition
$R$ between them. The case $|F\cap R|=2$, $G=R\setminus F$ is
impossible. Indeed $G$ is then the only possible quintuple neighbour
of $F$, and all singleton labels are in $F$ or $H$. Thus
$P_H S Q_F=0$ and $S Q_F=Q_F/2+Q_G Q_F$. Multiplying and using (2)
yields $0=Q_F P_H Q_F+Q_F Q_G Q_F$, whence $Q_G Q_F=0$.

Thus the only possible quintuple contacts are between $X$ and $Y$.
In particular $X,Y,Q-Y$ are projections and
$$
 SX=X/2+YX .
$$

## A third-moment identity

Set $h=\operatorname{tr}(XY)$ and
$a'=\operatorname{tr}(XA)$, $b'=\operatorname{tr}(XB)$,
$c'=\operatorname{tr}(XC)$, $d'=\operatorname{tr}(XD)$.
We claim
$$
 \operatorname{tr}\bigl(X(A+C-I/2)^2\bigr)=x-4h. \tag{3}
$$

For two types $E,F$ put $[EF]$ equal to the sum of the real parts of
the traces of ordered products of three distinct classes of types
$X,E,F$. This is symmetric in $E,F$. The contributing label sets
must be pairwise disjoint, by cyclicity. For example
$[CC]=\operatorname{tr}(X(C^2-C))$. By (2), $[AY]=h/2$.
Since $X,Y$ together account for all seven labels in $R$,
$[BY]=[CY]=[DY]=0$. Consequently $SX=X/2+YX$ gives
$$
 [AS]=a'/2+h/2,\qquad [BS]=b'/2,\qquad
 [CS]=c'/2,\qquad [DS]=d'/2 .
$$

The following table results from inserting a third class after a pair
of types $X,E$. For a cover insertion use all classes with coefficient
one. For a label insertion use the number of labels in $R$ or $J$ as
coefficient. The right side in each equation accounts for the two
classes already present. All other terms vanish by the disjointness
and quintuple contact rules.
$$
\begin{array}{c|l|l}
 E & \text{cover} & \text{label insertion}\\ \hline
 A &[AS]+[AC]+[AD]+[AY]=2a' & [AS]+[AC]+[AY]=a'\ (J)\\
 D &[DS]+[AD]+[BD]=2d' & [BD]=d'\ (R)\\
 B &[BS]+[BB]+[BC]+[BD]=2b' & [BS]+2[BB]+[BC]=2b'\ (J)\\
 C &[CS]+[AC]+[BC]+[CC]=2c' & [BC]+2[CC]=2c'\ (R)
\end{array}
$$
The first two rows give $[AD]=a'=d'/2$ and $[AC]=a'/2-h$.
The third gives $[BB]=[BD]=2a'$ and $[BC]=3b'/2-4a'$.
The fourth gives $[CC]=(c'+a')/2-h$ and
$c'=3b'/2-3a'-2h$. Finally inserting the six labels in $J$ after
$X$ alone gives
$$
 4x=(x/2+h)+3a'+2b'+c'+h,
$$
so $b'=x$. Since $[AA]=0$, the left side of (3) is
$x/4+2[AC]+[CC]=x-4h$ as claimed.

## Equality in the two-projection decomposition

The projections $Q-Y,Y$ have ranges spanning the whole space by
$Q\succeq I/2$. Let $e=q-d\ge0$ be the dimension of their common
range. Thus $s=d/2+e$. On the rest, the two-projection decomposition
gives one-dimensional sectors with $Q=1$ and planes with eigenvalues
$1\pm c$ for $Q$, where $c$ is the cosine of the angle between the
lines. Thus $c\le1/2$. There are at least $d-s$ planes with
$c=1/2$, since $\operatorname{rank} S\le s$. Each contributes one
to $y$ and $1/4$ to $h=\operatorname{tr}((Q-Y)Y)$. Therefore
$$
 y\ge e+d-s=d/2,\qquad 4h\ge4e+d-s=d/2+3e.
$$
The nonnegativity in (3) now gives
$$
 d/2+3e\le4h\le x\le q-y\le d/2+e.
$$
It follows that $e=0$, $x=y=s=d/2$, $4h=x$, $Q=X+Y$ and all
planes have $c=1/2$.

Now $A$ is a projection. Indeed two disjoint triples in $J$ cover
all of $J$, so sandwiching $S=X+Y-I/2$ between their classes leaves
only the identity term. Also $(A+C)X=X/2$ by (3), giving $a'+c'=x/2$
and $[CC]=0$. Thus $CX=(I/2-A)X$ implies
$$
 c'=\operatorname{tr}(XC^2)=x/4,\qquad a'=x/4,\qquad d'=x/2.
$$
In particular
$$
 a\le \operatorname{tr}(XA)+\operatorname{tr}(I-X)=5x/4. \tag{4}
$$

## The seven labels in $R$

Group the $X$ classes by the three-subset $H$ they use in $R$ and
the $Y$ classes by their complementary four-subset $R\setminus H$.
Different groups are orthogonal by (2). The planes can be taken
within these groups. This identifies the ambient space with
$\mathbb C^2\otimes\mathcal U$, where
$\mathcal U=\bigoplus_H\mathcal U_H$ has dimension $x$. The
projections $X,Y,S$ are the projections onto these lines tensored
with $\mathcal U$, respectively.
$$
 x_0=(\sqrt3,1)/2,\qquad y_0=(\sqrt3,-1)/2,\qquad s_0=(1,0).
$$

Use the invertible coordinate map from $\mathcal U\oplus\mathcal U$
to the ambient space
$$
 F(u,v)=r_x\otimes u+r_y\otimes v,\quad
 r_x=(-1,\sqrt3)/2,\quad r_y=(1,\sqrt3)/2.
$$
Put $K(u,v)=(v,u)$, $W(u,v)=(0,v)$ and $G=F^*F=I+K/2$.
For any operator $M$ write $\widetilde M=F^{-1}M(F^{-1})^*$.

For $\ell\in R$, the triple classes carrying $\ell$ sum to the
projection onto the complement of the corresponding quintuples.
This space is $F E_\ell$, where $E_\ell$ consists of the first
copies $\mathcal U_H$ with $\ell\in H$ and the second copies with
$\ell\notin H$. Indeed within each group the quintuples carrying
$\ell$ use the full $X$ or the full $Y$ projection, respectively.
The map $F$ is isometric on $E_\ell$, so the transforms of those
triple classes are orthogonal projections resolving $E_\ell$.

Using $P=I/2+2(I-X)+2(I-Y)$ and the seven resolutions at $\ell\in R$
gives
$$
 \widetilde A+\widetilde B+\widetilde C+\widetilde D=G^{-1}/2+2I,
 \qquad \widetilde B+2\widetilde C+3\widetilde D=3I+W.
$$
Each transformed $D$ class is orthogonal to the others and to all
transformed $C$ classes. For classes sharing a label of $R$ this
follows from the resolution on $E_\ell$. For disjoint label sets
in $R$ it follows since no coordinate belongs to five different
$E_\ell$. Thus $\widetilde D=VV^*$ for the isometric inclusion
of its range $\mathcal M$, and $\widetilde C V=0$. Subtracting
the two displayed identities yields
$$
 \widetilde A V=H_0 V,\qquad H_0=\tfrac53 I-W-\tfrac13K. \tag{5}
$$
Since $A$ is a projection, $\widetilde A G\widetilde A=\widetilde A$.
By (5) and multiplication of two-by-two matrices,
$$
 0=V^*(H_0 G H_0-H_0)V
   =V^*(\tfrac23 I-W+\tfrac16K)V .
$$
In the decomposition of $\mathcal M$ by $D$ classes, $V^*KV$ has
zero diagonal blocks, since $K$ swaps the two copies and a class
lies in some $E_\ell$. Also $V^*WV$ is block diagonal, since the
first coordinates of distinct classes are supported in distinct
$\mathcal U_H$ and the full spaces are orthogonal. Hence
$$
 V^*KV=0,\qquad V^*WV=\tfrac23 I .
$$
But $F^*XF=3W/4$, so
$$
 x/2=d'=\operatorname{tr}(XD)=\tfrac34\operatorname{tr}(V^*WV)
     =\tfrac12\dim\mathcal M.
$$
Therefore $K\mathcal M=\mathcal M^\perp$, by equality of dimensions.
The quadratic form of $K$ vanishes on both spaces.

## Counting the six labels in $J$

For $j\in J$, let $\mathcal V_j$ be the sum of the ranges of all
$X,Y,S$ classes carrying $j$. These ranges are mutually orthogonal,
so $\sum_{j\in J}\dim\mathcal V_j=2x+y+s=4x$.
A vector $v\in\mathcal V_j$ has the form
$y_0\otimes u_y+x_0\otimes u_x+s_0\otimes u_s$
with the three $u$'s pairwise orthogonal, since none of the three
lines is perpendicular to another.

If $Av=0$, then $\widetilde A F^* v=0$, so $g=H_0 F^* v\perp
\mathcal M$ by (5). For the three components $y_0,x_0,s_0$ the two
coordinates of $g$ are proportional to $(-5,1),(-1,2),(-2,1)$,
respectively. By orthogonality of the $u$'s this gives
$\langle g,Kg\rangle<0$ unless $v=0$. That is impossible on
$\mathcal M^\perp$. Thus $A$ acts injectively on $\mathcal V_j$.

The image of $\mathcal V_j$ lies in the sum of the ranges of
$A$ classes avoiding $j$. Their total ranks summed over $j$
are $3a$, since each such triple omits three labels of $J$.
Consequently $4x\le3a\le15x/4$ by (4), a contradiction.
$\square$
