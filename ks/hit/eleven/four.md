# Four additional bases in dimension eleven

**Theorem (computer-assisted).** Let four disjoint covers be orthonormal bases in complex
dimension eleven. Any four additional bases contained in their union
can be hit simultaneously by a transversal.

A transversal selects one ray of each cover in pairwise contact (nonzero
inner products). We use the theorem that a transversal through a specified
ray can hit one additional basis in this dimension, an estimate from the symmetrized product of two projections,
and seven exact local certificates.
The one-basis input is [proved here](../README.md). Together with
[the geometric reduction](../../ten_six.md) this forces minimum support
at most six in dimension eleven. By [Corollary 5.29](../../../RESULTS.md)
a KS example here needs at least five independent additional basis
constraints, so the real span of its projectors has dimension at most 36.
The [five-row extension](five.md) improves these bounds to six and 35.

## Doubles and their contacts

Suppose no transversal hits four given rows, labelled 1 through 4.
No ray occurs in three rows by the one-basis theorem through that ray.
Write $O,S,D$ for omitted rays, singles and doubles, also using these
symbols for sums of their rank-one projections. Counting covers and rows,
$$
 O+S+D=4I,\qquad S+2D=4I,\qquad O=D.
$$
Write $m=|O|=|D|$. There is a double, since otherwise every transversal
would hit every row.

The double groups $D_{ij}$ form three opposite pairs $12,34$ and $13,24$
and $14,23$. Different pairs are orthogonal. Relabel any chosen nonempty
group as $P=D_{12}$, and write
$$
 Q=D_{34},\qquad C=D_{13}+D_{23},\qquad E=D_{14}+D_{24}.
$$
These are projections and $O=P+Q+C+E$. Write $p,q$ for the ranks of
$P,Q$. Fix a unit representative $x\in P$. All contacts in the other
covers are omissions, singles of label 3 or 4, or rays of $Q$. Write
$B,A_3,A_4,Q^+$ for the respective contact sets and projection sums.
Let $c=|Q^+|$ and $a_j=|A_j|$.

No contacting pair $x,y$ with $y\in Q$ extends to a transversal. Hence
$|\langle x,y\rangle|\le1/3$. Indeed their common neighbours in the
remaining two covers must be mutually orthogonal. For their span
projection $T$, expansion gives $\langle x,Ty\rangle=2\langle x,y\rangle$,
so the unitary $2T-I$ gives the bound. Every such common neighbour is
an omission.

Put $h=\langle x,Qx\rangle\le c/9$. We have $h<1$ since otherwise every
contact of $x$ in row 3 would be shared with row 4, and hitting row 3
through $x$ would suffice. Define
$$
 J=I-Q,\qquad w=Jx/\sqrt{1-h}.
$$
Both $A_3,A_4$ are subprojections of $J$ containing $w$, by expansion in
rows 3 and 4. We also have $Bx=Ox=x+Qx$. A triangle of contacts among
the neighbours of $x$ cannot hit both missing labels. In particular
$\operatorname{tr}(BA_3A_4)=0$.

## Local estimates

The integer certificates described below imply the following.

1. At every double, $c\le4$, $11\le a_3+a_4+c\le12$ and $|B|\ge7$.
2. If $c=2$ and $a_3+a_4+c=12$, the cover containing $x$ has at least
   four rays belonging to exactly one of rows 3 and 4.
3. When $2\le c=q\le4$, in each other cover $x$ contacts at least two
   singles. For every two other covers some two omitted rays in those
   covers contact each other and $x$.

## Size constraints from two projections

On the range of $J$ put $L=A_3+A_4$ and
$H=(A_3A_4+A_4A_3)/2=L(L-I)/2$. Then $\operatorname{tr}(BH)=0$
and $Hw=w$, with
$$
 \langle w,Bw\rangle \ \ge\ \frac{|\langle w,Bx\rangle|^2}{\langle x,Bx\rangle}
 =\frac{1-h}{1+h}\ \ge\ \frac{9-c}{9+c}.
$$
Let $r$ be the dimension of the negative eigenspace of $H$, and $\ell$
the dimension of $\operatorname{ran}A_3\cap\operatorname{ran}A_4$.
Since the quadratic form is nonnegative on either range and zero on
either kernel, and the intersection is an eigenspace of eigenvalue one,
$$
 1\le\ell,\qquad r\le a_j-\ell,\qquad r\le11-q-a_j,\qquad
 2r\le10-q .
$$

For completeness, take a unit eigenvector $z$ of $L$ of eigenvalue
$1-u$ with $0<u<1$. These give all negative eigenvalues of $H$.
Since $C$ is orthogonal to $P$ and $A_3$,
$$
 \|Cz\|^2\le\|(I-A_3)z\|^2-\|P(I-A_3)z\|^2.
$$
Adding the analogous inequality for $E,A_4$, the two subtracted terms
sum to at least $(1+u)^2\|Pz\|^2/2$. Consequently
$$
 \langle z,Bz\rangle\le\langle z,Oz\rangle
 \le 1+u+\bigl(1-(1+u)^2/2\bigr)\|Pz\|^2
 \le \max(1+u,3/2).
$$
Multiplying by $u(1-u)/2$ gives at most $1/(3\sqrt3)$.
Thus
$$
 \frac{9-c}{9+c}\le\frac{r}{3\sqrt3}.                         \tag{1}
$$
This forces $c\ge2$ (if $c=0$ use $r\le5$, and if $c=1$ use $r\le4$).
In particular both sides of any occupied pair are nonempty.

With only one occupied pair we have $C=E=0$. Each negative direction
then contributes at most $1/8$ since $JBJ\preceq JPJ\preceq J$.
The requirement $(9-c)/(9+c)\le\lfloor(10-c)/2\rfloor/8$ fails for
$c=2,3,4$. Hence at least two pairs are occupied.

Every occupied group now has size at most four. Indeed $C,E$ both have
rank at most $11-q-r-1$, by orthogonality to $Q$ and to $A_3,A_4$
respectively. This bound is at most four since (1) gives $r\ge4$ at
$q=2$, $r\ge3$ at $q=3$, and $r\ge2$ otherwise. Each group can be
counted in $C$ or $E$ by starting at another occupied pair.

## Why some group has size two

Suppose all groups have size at least three. There are only two occupied
pairs since $C,E$ each have rank at most four. Each pair has intersection
dimension at most one by
$\operatorname{tr}(PQ)\le pq/9\le16/9$.
Thus $12\le m\le13$ by the ambient dimension. In either case there is a
pair of sizes $3,3$ with nonzero intersection. At $m=13$ both pairs
must have nonzero intersection.

Relabel this pair $P,Q$. Its $3\times3$ cross matrix has a singular value
one and squared Frobenius norm at most one. Hence it has rank one and
all its entries have modulus $1/3$. Phase the rays to make all these
entries $1/3$. For every $x\in P$ and $y\in Q$ the reflection argument
above now gives $(2T-I)x=y$. In particular
$$
 x+y=2\sum_{o\in O\,:\,o\text{ sees }x,y} o\langle o,x\rangle .
$$
Let $M$ have the omitted unit vectors as its columns and $k_o$ count
the members of $Q$ seen by $o$. Summing this last identity over $y$
gives
$$
 2M\operatorname{diag}(k_o)M^*x=3x+3Qx=3MM^*x .
$$
Therefore $\operatorname{diag}(2k_o-3)M^*x$ belongs to $\ker M$
for each of the three $x$. These vectors are independent. The diagonal
factor is invertible and $M^*$ is injective on the range of $P$
since $MM^*=O\succeq P$. But $\dim\ker M=m-\operatorname{rank}D\le2$
by the two intersection bounds. This contradiction proves the claim.

## The exact number of doubles

Now choose $q=2$. Then $c=2$, $r=4$, $a_3=a_4=5$ and $\ell=1$.
Thus $A_3,A_4$ together span the nine-space $\operatorname{ran}J$.
Their orthogonal complements *within that space* have zero intersection.
They contain $C,E$ respectively, so the ranges of $C,E$ are disjoint.
Also $\operatorname{tr}(PQ)\le8/9$, so the ranges of $P,Q$ are disjoint.
This gives $m\le11$. In particular there are exactly two occupied pairs.

In each pair one side has size at most three, since two groups of size
four would leave room for at most three further doubles. At $q=3$ we
have $r\le3$, and (1) forces $c=3$. At $q=2$ we have $c=2$. Thus
**all opposite pairs of rays are in contact**, so estimate 3 applies at
every double. Opposite groups use disjoint sets of covers.

Every cover contains a double. To see this, suppose cover $i$ has none,
and write $O_i$ for its omissions. For each opposite pair we have
$P O_i Q=PQ$. Indeed expansion in that cover uses only omissions
between two rays with complementary labels. Put
$F(Y)=\operatorname{tr}(Y^3-Y)/6$. Then
$$
 D^2-D=\sum(PQ+QP),\qquad F(D)=\sum\operatorname{tr}(PQ),
$$
summing over the occupied pairs. Using $O=D$ and $O_i^2=O_i$ gives
$$
 F(O-O_i)=F(D)-\tfrac12\operatorname{tr}(O_i(D^2-D))=0 .
$$
This is impossible. By estimate 3 at a double in another cover, some
two omitted rays outside $i$ are in contact. Their projections already
give a positive value of $F$ on their sum. Adding a projection $Y$
to a positive operator $X$ increases $F$ by
$\operatorname{tr}(Y(X^2+X))/2\ge0$.

Take a double $x$ in each cover $i$ and an opposite double $y$ in
a different cover. By estimate 3 at $y$, in the remaining covers there
are two contacting omissions both seeing $y$. At least one misses $x$,
or the resulting transversal would hit all rows. Together with the
seven omissions seeing $x$ this forces $m-|O_i|\ge8$. Summing over
the four covers gives $3m\ge32$. Thus $m=11$.

## The last three size patterns

Take any $P$ opposite a group $Q$ of size two. In a cover $i$ containing
$p_i>0$ members of $P$, let $s_i$ count singles of label 3 or 4, and
let $b_i$ count doubles from $C,E$. We claim that
$$
 s_i+b_i\ge4,\qquad s_i\le p-p_i,\qquad
 s_i\ge2\quad\text{if }p_i<p.                              \tag{2}
$$
The first bound is estimate 2. The last follows from estimate 3 at a
member of $P$ outside $i$.

For the middle bound choose $x\in P$ in cover $i$. The complements of
$A_3,A_4$ in $\operatorname{ran}J$ have disjoint ranges. They contain
all the rays of $C,E$ respectively and the singles of the corresponding
label in cover $i$. These $9-p+s_i$ vectors are therefore independent.
All are orthogonal to $J$ applied to the span of the $p_i$ rays, which
has dimension $p_i$ since $P,Q$ have disjoint ranges. This proves (2).

The sizes add to eleven and are between two and four.

* If a pair has sizes $2,2$, each side has to lie in a single cover
  by (2). Both covers need four doubles of the other pair, which
  contains only seven in total.
* Otherwise take a group $P$ of size three opposite a group $Q$ of size
  two. The other pair has sizes $3,3$ or $2,4$. By (2), either all
  three members of $P$ are in one cover, or they occupy three covers
  one apiece.
  In the first case that cover needs four doubles of the other pair.
  They all come from the same side, so its size is four and its opposite
  has size two. Applying (2) to this size-four group would require four
  doubles from $P,Q$ in its cover. Only the three from $P$ are there.
  In the second case each occupied cover needs at least two doubles of
  the other pair. These six doubles split into three groups of two,
  one group per cover, with opposite sides separated. This requires
  even sizes, hence $2,4$. The side of size four has two in each of two
  covers. Applying (2) to it requires at least two doubles from $P,Q$
  in each of those covers, which contain just one from $P$ and none
  from $Q$.

This finishes the proof subject to the local certificates.

## Verifying the local estimates

Run `python -I four.py` in this directory. Verification uses only the
standard library. The optional generator `build_four.py` is separate.

The symmetric model uses the three other covers with four classes each
for contacts, by membership mask in rows 3 and 4. Letters 0 through
11 correspond to four times the cover number (starting at zero) plus
the mask. Use the sum of the class projections for each letter.
Letters 12 and 13 are $W=xx^*$ and $R=ww^*$. Letters 14 and 15 are
$U,V$, the projections on rays exclusive to rows 3 and 4 respectively
in the cover of $x$. Letter 16 is $N=Q-Q^+$, the unretained common
part. Letters 17 through 22 are the unretained exclusives by other
cover and label. All letters are orthogonal projections.

Averages are over permutations of the three other covers and over
exchanging the missing labels. The asymmetric model fixes the first
other cover and assumes $c=q$, so $N=0$. It drops letters 16 through 22.
The following constraints apply.

* Distinct classes sharing a cover or label are orthogonal, with no
  cover assigned to $N$. Unretained exclusives and $N$ are perpendicular
  to both $x,w$ since they are perpendicular to $x$ and either killed or
  fixed by $Q$. Also $Q^+R=0$. A cyclic trace of three retained letters
  vanishes when their labels hit both missing rows, by nonexistence of a
  completing triangle. On each retained common class $Y$ the pair bound
  gives $\operatorname{tr}Y\ge9\operatorname{tr}(WY)$.
* Each retained cover sum and retained row sum is a projection containing
  $W$. Every full row in the symmetric calculation resolves the identity.
  Furthermore
  $$
  WB=W+WQ^+,\qquad W=WR+WQ^+,\qquad R=RA_3=RA_4.
  $$
  The second holds by the normalized residual construction. The model
  multiplies these identities by words of length up to two, or three
  for full row identities, and takes real traces.
* The positive operators used include each letter, the identity, the
  complements of the orthogonal class sums, the retained cover and row
  sums minus $W$, and $A_j-R$, $I-Q^+-R$, $R+Q^+-W$. The last is positive
  since $x$ lies in the span of $w$ and the retained common rays.
  The sum of projections of all rays in neither of rows 3 and 4 is
  $2I+Q$. Removing $W$ and $B$ gives a positive operator. Removing
  instead all those rays in the cover of $x$ and $B$ gives
  $I+Q+U+V+N_0-B\succeq0$, with $N_0$ the part of $N$ in that cover.
  Hence $I+Q+U+V+N-B\succeq0$ also. The asymmetric model uses the
  latter bound with $N=0$, and also
  $2I-B\succeq0,\ 4I-2B-A_3-A_4\succeq0$ from $S+2O=4I$.

For positive $Y,Z$ the entries
$\operatorname{Re}\operatorname{tr}(Y L_i Z L_j)$ form a Gram matrix
for the real Hilbert–Schmidt inner product using
$Y^{1/2}L_iZ^{1/2}$ with $L_i$ a letter or identity.
Traces of words $XYXZ$ are nonnegative for projections $X,Y,Z$.
Each averaged moment has magnitude at most eleven and the root trace
is one. Each certificate combines the Gram matrices via integer sums
of squares, the inequalities with nonnegative integer coefficients
and the equalities with signed integer coefficients. The coefficient
on the root trace plus eleven times the sum of all absolute residual
coefficients is strictly negative.

* `right`, `unionlow`, `unionhigh`, `o6` give estimate 1 by excluding
  respectively $c\ge5$, $a_3+a_4+c\le10$, $a_3+a_4+c\ge13$, $|B|\le6$.
* `c2hsmall` gives estimate 2 by excluding
  $c\le2,\ a_3+a_4+c\ge12,\ \operatorname{tr}(U+V)\le3$ together.
* `s` and `oo` give estimate 3 under estimate 1 and $2\le c=q\le4$.
  They exclude respectively at most one retained single in the first
  other cover and zero trace between the two remaining retained omission
  projections.
