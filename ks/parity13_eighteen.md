# The minimal singleton count is also impossible in dimension eighteen

Assume the setup of [the minimal-count argument](parity13_minimal.md)
with $d=18$, $s=9$. We use its notation. By the
[seven-singleton-label theorem](parity13_singletons.md) the number
of labels carrying singleton classes is between seven and nine.
Write $J$ for those labels, $R$ for the others, and call a label in
$J$ simple if $Z_j$ has rank one. There are at most two nonsimple
labels in $J$.

## Equality at each simple label

Consider the three line pairs of lists for a simple label $j$ in
the minimal-count argument. Since the total rank omitting $j$ on
the two sides is $m+3=12$, each line uses exactly four masks, each
of rank one. All masks omitting $j$ are used. In fact every nonzero
quintuple class has rank one. There are at least five simple labels.
If there are exactly five, there are six labels in $R$, and a
quintuple using all five simple labels cannot have a contact, since
its opposite mask would need all of $R$. Every mask needs a contact
since both lists resolve $U$.

Write $f_A,g_B$ for unit vectors spanning $X_A,Y_B$. Their overlap
matrix is unitary of order nine. Join $A,B$ when the entry is
nonzero. Every vertex has degree at least three by the $2/3$ bound.
An edge has complementary triple $C$ in $J$, and the memberships
in $R$ on its two sides are complementary. Thus in each connected
component the sets of labels in $R$ are fixed on each side.

For a simple label $j$, the edges with $j\in C$ form three disjoint
complete rectangles, of sizes $1\times3,2\times2$ or $3\times1$.
Indeed each of the three basis lines in the argument at $j$ gives
one such rectangle. Each rectangle has rank one and sum of squared
entry moduli one, since the entries factor through the common line.
In particular the single vertex on the short side of a star has
degree exactly three in the full graph.

Two rows of a $2\times2$ rectangle have identical supports in the
full matrix. Indeed the rectangle is rank one with singular value
one. The other columns restricted to these two rows lie in the
line perpendicular to its column space, by unitarity, so either
both entries or neither are nonzero. Likewise for columns.

## All degrees equal three

Suppose a row has degree at least four. If it is in a rectangle
of size $2\times2$, call the other row its twin. The two masks must
agree on all simple labels. Otherwise one row omits a simple label
used by the other, so all its edges have that label in the
complementary triple. No simple-label rectangle permits four such
edges at one vertex. The masks have equal size, agree on $R$ and
are distinct, so there must be exactly two nonsimple labels, one
in each mask. The twin is unique.

All neighbouring columns omit both nonsimple labels. Thus every
complementary triple at this row contains the other nonsimple
label and a pair of the five simple labels. The distinct pairs
form a graph of maximum degree two on at most five vertices.
Indeed a simple label occurs at this row in at most two edges
since a star centred on the row would exhaust its norm. When the
simple label occurs twice the two corresponding columns are
proportional on the twin rows by their $2\times2$ rectangle.
Consequently columns from one connected component of the graph
of pairs are proportional on the twins. If all edges lie in one
component this contradicts orthogonality of the rows. Otherwise,
with at least four edges, there must be a triangle and a single
edge. The column of that single edge must have norm one on the
two rows, since the others span just one line and the two rows are
orthonormal. This contradicts the bound $2(2/3)^2<1$.

It remains to consider a row of degree at least four belonging
to no $2\times2$ rectangle. Each simple label in its complementary
triples occurs just once, in a star centred on the column. With
no nonsimple label this needs at least twelve simple labels.
With one nonsimple label it needs at least eight, when there are
only seven. With two nonsimple labels the row itself cannot carry
either one, since there would need to be eight simple labels
among just five. It must carry a label in $J$, since the set of
labels in $R$ is fixed on each side of its component and distinct
row masks occur there (each column has degree at least three).
This label must be simple. Thus at most four simple labels remain. There must be
exactly four neighbours, with complementary triples each consisting
of both nonsimple labels and one of the four simple labels.
Write $a$ for the simple label of the row. The column for a
complementary triple containing $j$ has degree three, and all its
neighbours omit $j$ and have just one label in $J$. Their only
possibilities for this label are $a$ and the two nonsimple labels.
Thus four orthonormal columns are supported on just three rows,
which is impossible. The argument for columns is identical.

## Three square blocks

A unitary matrix with exactly three nonzeros per row and column
has connected components of order three or four. To see this,
two rows meeting in one column must share at least one more.
If two have identical supports, the third entries of their three
columns must all belong to one row, since each additional row
meeting their support uses at least two of these columns.
This gives a full block of order three. Otherwise the three columns
of any row meet three other rows, one using each possible pair.
The third columns of these three rows coincide by orthogonality.
This gives a block of order four. Since $9$ is a sum of threes
and fours only as $3+3+3$, our overlap matrix consists of three full
blocks. Write $U_b$ for their spaces, $b=1,2,3$.

For any $j\in J$, put $z_j=\operatorname{rank}Z_j$ and
$D_j=I-X(j)-Y(j)$. On each block, $Z_j$ compresses to $D_j/3$.
Indeed all row-column pairs there are contacts, so the matrix
elements between the two bases have precisely these values by
(2) of the minimal-count argument. Since $\operatorname{tr}D_j=3z_j$
by taking traces, and the rank of each compression is at most
$z_j$, the restriction of $D_j$ has rank exactly $z_j$ on every
block.

No label can appear on both sides of a full block. Thus each
$j\in J$ is assigned to one side and omitted on exactly $z_j$
vertices of that side. The assignment is unambiguous since
$z_j<3$ except possibly for one label, which when $z_j=3$ is
omitted everywhere in the block. Each complementary triple is
formed from the omissions on the row and the column. The numbers
of omissions are constant on each side and positive by distinctness
of masks. They are therefore one and two, in some order. We may
interchange the sides of any block by changing the sign of the
second physical coordinate there, which swaps $x,y$ and fixes $z$.
Orient each block with one omission on the row side. A label with
$z_j=3$ must be on the column side in this convention, since its
use for the sole row omission would give identical rows as masks.
Likewise a label with $z_j=2$ can occur only on the column side.

Thus each block has three distinct simple row labels and three
distinct pairs of column labels. These names refer to omissions.
For $j\in J$ there are isometries
$L_{bj}:\mathbb C^{z_j}\to U_b$ giving an isometry onto
$\operatorname{ran} Z_j$ by
$$
 t\longmapsto 3^{-1/2}(L_{1j}t,L_{2j}t,L_{3j}t).
$$
Indeed the compression just proved specifies their ranges, the
row or column lines of the omissions of $j$. For simple $j$ write
$l_{bj}$ for the unit vector given by this isometry in block $b$
before scaling. Orthogonality gives
$$
 \sum_b L_{bi}^*L_{bj}=0 \qquad(i\ne j). \tag{1}
$$

## Possible distributions of row labels

A simple label has a binary word of length three indicating the
blocks in which it is a row label. Two simple labels give a
nonzero inner product of modulus less than one in a block when
their bits differ. At equal bits the inner product vanishes
unless the two are paired as column labels, in which case it has
modulus one. Thus by (1), labels with identical words cannot be
paired in only one block. Words differing in one place require
pairing in both other places. The latter is impossible when there
are five or six simple labels, since in these two cases there are
no simple-simple column pairs. For five simple labels there are
two labels of rank two, which must occur together exactly once or
else some pairs would repeat. For six there is one label of rank
three. With at least seven simple labels a distance-one pair
would require the words $000$ and a word of weight one. Neither
could repeat and there could be no other word of weight one,
since the required pairings would conflict. The total number of
ones would then exceed nine.

So distinct words have distance at least two. If there are words
of opposite parity they are complements and there is no third
distinct word. Otherwise all words are odd since there are nine
ones. The three weight-one words must occur equally often, say
$t$ times each, with $111$ occurring $3-t$ times.

If a rank-two label is present, a simple label appearing as a row
exactly once must pair with this rank-two label in both other
blocks. Indeed in (1) the term for the row block is a vector
of norm strictly between zero and one, since it is the projection
of a row onto two of the three columns. Each other term has norm
zero or one. With two rank-two labels this pairing is impossible.
With one rank-two label there are seven simple labels and the
odd-word case would require $t=2$, hence twelve such pairings
but only six places.

The following cases remain.

1. The row labels are always the same three simple labels.
2. There is one rank-three label and the other six labels are
   two fixed groups of three which can exchange sides.
3. All nine labels are simple, in three groups of three,
   each group serving as the row labels in one block.

## A sign requirement on triples

For any triple $C$ and any vector in the range of $P_C$, write it
uniquely as
$$
 r_x\otimes u+r_y\otimes v,\qquad
 r_x=(-1,\sqrt3)/2,\quad r_y=(1,\sqrt3)/2 .
$$
Here $u$ lies in the span of columns whose masks avoid $C$,
$v$ lies in the corresponding span of rows, and
$Z_C u=Z_C v$ with $Z_C=\sum_{j\in C}Z_j$. These conditions follow
from orthogonality at each label of $C$. Let $(u_a,v_a)$ come from
an orthonormal basis of this range. If $C$ occurs as the
complementary triple of a contact, then
$$
 \sum_a\operatorname{Re}\langle v_a,u_a\rangle
  =-\tfrac13\sum_{A,B}\left|\langle f_A,g_B\rangle\right|^2<0, \tag{2}
$$
where the sum on the right is over contacts with this complementary
triple. Indeed the only nonzero overlaps between allowed rows and
columns are such contacts. For each of them
$$
 -\tfrac34\sum_a\langle f_A,v_a\rangle\langle u_a,g_B\rangle
  =\langle x\otimes f_A,P_C(y\otimes g_B)\rangle
  =\tfrac14\langle f_A,g_B\rangle
$$
by (1) of the minimal-count argument. Expanding the inner products
gives (2). In particular a contradiction follows if the allowed
rows and columns have the same cross inner products through $Z_C$
as through the identity, since then
$\langle v,u\rangle=\langle Z_C v,Z_C u\rangle\ge0$.

## Fixed sides with no rank-three label

Suppose the same three labels are always rows and no label has
rank three. We claim there is a column pair $k,l$ repeated in
all blocks, with two orthonormal vectors in
$\operatorname{ran}(Z_k+Z_l)$ supported on its three column lines,
each having norm $1/\sqrt3$ in each block. With no nonsimple labels,
or one of rank two, each simple column label always has the same
partner. Indeed a partner occurring just once contradicts (1),
and at least one all-simple pair exists. This proves the claim
in those cases.

With two rank-two labels $H,H'$ the remaining simple column labels
again have fixed partners by (1). In each block $H,H'$ are paired
together once and each is paired with one simple label. The matrices
$L_{bH}^*L_{bH'}$ are rank one, with left and right directions the
preimages of the common column line. Their sum vanishes. Thus on at
least one side these three directions are collinear. Indeed writing
the sum as the product of a $2\times3$ and a $3\times2$ matrix,
their ranks add to at most three. On this side the perpendicular
direction maps to the column paired with the simple label in
every block. These two labels give the claim.

Take $C$ to consist of this fixed pair and any row label $j$.
The allowed space of rows has one line per block and contains
the singleton unit vector $h$ for $j$. The allowed column space
has one line per block and contains the two orthonormal vectors
just constructed. In the case of two rank-two labels, the remaining
direction of $Z_k+Z_l$ is orthogonal to the column space. Projection
from the row space to the column space is diagonal by blocks. The
image of $h$ is orthogonal to the two column vectors, hence lies
on the third basis line, which also has equal component moduli
by completeness. Since $h$ has equal component moduli, the
diagonal entries of the projection have the same modulus. It
is therefore a scalar multiple of a unitary between these spaces.
It maps the rows perpendicular to $h$ into the span of the two
column vectors. This means the cross inner products are unchanged
through $Z_C$. For $h$ this is immediate, and for the remaining rows
only their projections onto the two column vectors contribute.
This contradicts (2).

## One rank-three label

Let $H$ have rank three. Choose coordinates on each block so
$L_{bH}=I$. Interchange sides in individual blocks so the two
groups of simple labels always use the same respective sides.
Writing $A_b,B_b$ for the unitary matrices of their vectors
$l_{bj}$ on those sides, (1) gives $\sum_b A_b=\sum_b B_b=0$.
Orthogonality of the block rows of the full singleton change of
basis also gives
$$
 I+A_b A_c^*+B_b B_c^*=0\quad (b\ne c).
$$
Using common coordinates and numbering the blocks $0,1,2$, we
may therefore write
$$
 A_b=D^b,\qquad B_b=D^{-b}V,\qquad D+D^*=-I,\qquad D^3=I
$$
with $D,V$ unitary. Indeed set $A_0=I$, $D=A_1$, $V=B_0$.
Then $A_2=-I-D=D^*$ by unitarity, and the block-row identities
give the $B_b$.

Choose $C$ to consist of $H$, one row label $i$ and one column
label $k$. The allowed vectors in each block are the corresponding
columns of $A_b,B_b$, respectively. Between a row in block $b$ and
a column in block $c$, the matrix element of $Z_C$ is the $ik$
entry of
$$
 (A_b^*B_b+A_c^*B_c+A_b^*B_c)/3
   =(D^b+D^c+D^{-b-c})V/3 .
$$
This is zero for distinct blocks, and exactly the row-column
overlap within one block. This again contradicts (2).

## Three groups of simple labels

Call the groups $1,2,3$, with group $b$ on the rows in block $b$.
In each block all column pairs run between the other two groups.
Indeed if two labels of group $i$ were paired in a block, they
would have to be paired in both blocks where they are columns.
For a different group $j$, consider the inner products between
these two labels and all labels of group $j$. In the third block
they vanish, since the two labels occupy a column together.
In block $j$ the resulting matrix has rank at most one by the
same pairing. Thus (1) gives rank at most one in block $i$ too.
But there the two rows meet at least two distinct columns of
group $j$. Every two-by-two minor of a three-by-three unitary
with no zero entries is nonzero, a contradiction.

Use the three row vectors of block $b$ as its coordinates.
For $b\ne c$ let $U_{bc}$ be the unitary matrix of the three
vectors of group $c$ there. For distinct $b,c,t$ write
$M_{bc}=U_{tb}^*U_{tc}$, a monomial unitary by the column pairings.
Set diagonal blocks of $U,M$ to zero. The singleton basis is
$(I+U)/\sqrt3$, so $U$ is normal, and (1) gives $U+U^*=-M$.
Thus $U$ commutes with $M$. For distinct indices,
$$
 U_{bc}M_{ct}=U_{bt}=M_{bc}U_{ct}.
$$
The first equality is by definition and the second by commutation.
Permuting and rephasing label vectors within each group, and using
the same changes on the corresponding row coordinates, arrange
$M_{12}=M_{23}=I$. Write $M_{31}=P$. These equalities now give
$U_{12}=U_{13}=U_{23}=V$ and $U_{21}=U_{31}=VP$.
Comparing blocks $12$ and $13$ of $U+U^*=-M$ forces $P=I$.
Thus all off-diagonal blocks of $U$ are the same unitary $V$,
with $V+V^*=-I$.

Choose $i\ne k$ and let $C$ select indices $i,k,k$ in the three
groups. This triple is the complement of a contact only in the
first block. Put $w=V_{ik}\ne0$ and $r=V_{kk}$. The allowed
coordinates from (2) are
$$
 u=(t V e_k,0,0),\qquad v=(a e_i,b e_k,c e_k),
$$
using standard basis vectors. Orthogonality to the three singleton
vectors gives
$$
 wt=a-w(b+c),\qquad
 t=\overline w a+b+\overline r c=\overline w a+\overline r b+c .
$$
Hence $b=c$, $a=w(t+2b)$ and
$$
 b=\frac{1-|w|^2}{1+\overline r+2|w|^2}\,t.
$$
Since $\operatorname{Re}r=-1/2$, the coefficient has positive real
part. Thus $\operatorname{Re}\langle v,u\rangle
=\operatorname{Re}(\overline a wt)\ge0$, contradicting (2) in
the last case. This excludes dimension eighteen. $\square$
