# Five additional bases in dimension eleven

**Theorem.** For four disjoint covers in dimension eleven, any five
additional bases in their union can be hit simultaneously by a transversal.

**Theorem (computer-assisted).** In complex dimension eleven any
five bases from a union of four disjoint covering bases can be hit
simultaneously by a pairwise nonorthogonal transversal. By
[Corollary 5.29](../../../RESULTS.md), at least six additional
independent basis constraints are necessary for KS, and the 44 ray
projectors can span at most 35 real dimensions.

Suppose five additional bases (rows) in four disjoint covers in dimension
eleven have no common transversal. By the [four-row theorem](four.md) they form a
shortest obstruction. No ray belongs to four rows by the [one-basis theorem](../README.md)
through a prescribed ray. By the [multiplicity-two argument in dimension
eleven](../five.md#dimension-eleven-with-multiplicity-at-most-two), some ray belongs to three rows.

Let $T,D,L,O$ be the rays used three, two, one and zero times, also
writing the letters for sums of their projections. Then $T$ is a
projection since triples share a row. Counting gives
$$
 D+2T=I+O,\qquad L+2O=3I+T .
$$
For each triple type, call its two missing labels its edge.

## At a triple

Take a triple $x$ of type $123$, with edge $45$. Let $P$ denote its
whole type, $Q$ the group common to rows 4 and 5, and $C,E$ the
nonsingles in those rows outside $Q$, respectively. Let $M$ consist
of all rays outside $P$ appearing at least twice among rows 1, 2 and
3. These are projections. The sum $P+M$ is a projection of rank
at most ten by the [replacement lemma](../../nine.md) for three rows.
The [line argument](../line.md) improves this to nine, though the
weaker estimate suffices. Write $T_Q$
for the triples in $Q$. Then
$$
 O=2P+Q+C+E+M+T_Q-I.
$$
Write $p,q$ for the ranks of $P,Q$. Use the four-row notation
$B,A_4,A_5,Q^+$ for omitted, single and common contacts of $x$,
$a_j,c$ for the counts of retained singles in row $j$ and common
rays, $J=I-Q$, $h=\langle x,Qx\rangle$ and $w=Jx/\sqrt{1-h}$.
The same reasoning gives $Bx=x+Qx$, $h\le c/9$, $h<1$ and
$A_4w=A_5w=w$.

The symmetric certificates of the four-row theorem apply unchanged.
They concern two rows missed through a prescribed ray. In particular
$c\le4$, $11\le a_4+a_5+c\le12$ and $|B|\ge7$. Both $P,Q$ are
orthogonal to $C,E$, and $JOJ\preceq J(P+C+E)J$ because $P+M\preceq I$.
Thus the angle argument of that theorem applies, giving
$$
 \frac{9-c}{9+c}\le\frac{1-h}{1+h}\le b:=\langle w,Bw\rangle
 \le\frac{r}{3\sqrt3},\qquad
 r\le\min(a_j-1,11-q-a_j),\qquad 2r\le10-q
$$
for the negative rank $r$ of $(A_4A_5+A_5A_4)/2$. In particular $c\ge2$.

### Excluding four common contacts

Suppose $c=4$. If $r=3$ then $q=4$, $a_4=a_5=4$, and both complements
$J-A_4,J-A_5$ have rank three. Their pairing is nonsingular. Otherwise
a nonzero vector in the first complement perpendicular to the second
belongs to $\ker A_4\cap\operatorname{ran} A_5$, giving a null vector
of the symmetrized product perpendicular to the range of $A_4$.
Adding it to that range gives a nonnegative subspace of dimension five
in a seven-space with negative rank three, impossible. Within the two
complements the unretained exclusives $U,V$ in the cover of $x$
are orthogonal. Their total rank is therefore at most three. The
certificate **c4u12h3** excludes these counts.

If $r\le2$, then $b<0.385$ and $h>0.444$. Phase each of the four $y$
in $Q^+$ so $s_y=\langle y,x\rangle>0$. For $o$ an omitted contact
of $x$ put $z_o=\langle o,x\rangle$, $v_o=\langle o,Qx\rangle$ and
let $k_o$ count the $y$ seeing $o$. As in the reflection argument, the
common neighbours of $x,y$ are orthogonal omissions. For their span
projection $T_y$,
$$
 \|(2T_y-I)x-3s_y y\|^2=1-9s_y^2.
$$
Projecting onto these common neighbours, summing over $y$ and applying
Cauchy–Schwarz gives
$$
 \left\|v-\tfrac13\operatorname{diag}(k_o)z\right\|
 \le\tfrac23\sqrt{4-9h}<0.043.
$$
On the other hand $\|z\|^2=1+h$, $\langle z,v\rangle=2h$ and
$\|z-v\|^2=(1-h)b$. Thus with $\alpha=2h/(1+h)$,
$$
 \|v-\alpha z\|^2=(1-h)\left(b-\frac{1-h}{1+h}\right)<0.015^2 .
$$
But $0.61<\alpha\le8/13$, so every $k_o/3$ differs from $\alpha$ by at
least $2/39$. This gives a distance of at least
$(2/39)\sqrt{1+h}>0.061$, contradicting the two upper bounds.

### Excluding two common contacts

At $c=2$ the angle bound forces $q=2$, $r=4$ and $a_4=a_5=5$.
The certificate **mc2** below rules this out. Hence every triple has
$c=r=3$, $q=3$ or $4$, $a_4,a_5\ge4$ and $1/4<h\le1/3$.

## Geometry of the edges

There is a triple with $q=3$. In fact two edges of size $q=4$ cannot
share a label. If they did, the two corresponding common groups in
that row would have to share a ray since the row also has at least
four singles. This ray is a triple with a complementary edge whose
common group contains both original triple types. They both miss the
new ray by orthogonality, contrary to $q-c\le1$.

At any triple there must be another edge sharing a label with its edge.
Otherwise all other triples lie in $Q$. On $J$, the singles of labels
4 and 5 sum to $2J-C-E$, and $JTJ=JPJ$. Therefore
$$
 2JBJ\preceq 2JOJ\preceq J(I+P+C+E)J .
$$
For each unit negative direction $z$ with
$(A_4+A_5)z=(1-u)z$, apply the four-row bound on $P+C+E$ to obtain
$\langle z,Bz\rangle\le\max(1+u/2,5/4)$. Each direction contributes
in modulus at most
$$
 \frac{u(1-u)}{2}\max(1+u/2,5/4)<0.159
$$
by elementary maximization. This contradicts $b\ge1/2$ at $r=3$.
In particular the edges cannot all have $q=4$.

Choose a triple type $P$ of edge $45$ with $q=3$. All other triples
belong to $C$ or $E$ since $Q=Q^+$. Each such triple type in $C$
requires three complementary doubles in $E$, and conversely. Since
$C,E$ have ranks at most four, each contains at most one triple type.
Write $Y$ for all triples outside $P$ and $y=|Y|$. We have
$1\le p,y\le4$. Indeed $P$ must fit in the corresponding group at
another triple. If both $C,E$ contain triples, each contains exactly
one triple and three doubles, giving $y=2$. In this case their ranges
have intersection dimension at most one since $A_4,A_5$ span at least
a seven-space in $J$. Their span therefore has dimension at least
seven. The ranges of $P,Q$ are orthogonal to it, giving
$p+3-\lfloor p/3\rfloor\le4$ by $\operatorname{tr}(PQ)\le p/3$.
Consequently $p=1$. Test **z12** below excludes this case.
We now have exactly two edges, sharing one label.

### A rank-three group cannot intersect its opposite

For any triple type $P$ of rank three with $T_Q=0$, the ranges of
$P,Q$ have zero intersection. Otherwise the squared Frobenius norm
$\operatorname{tr}(PQ)$ is at least one, but each row of the transition
matrix sees exactly three entries of modulus at most $1/3$. Thus equality
holds, the matrix has rank one, and phasing reduces the nonzero columns
to the all-$1/3$ matrix. There are exactly three such columns. The
saturation argument of the four-row theorem applies because
$Ox=x+Qx$ for every $x$ in this group. In particular
$POP=P+PQP\succeq P$, so the analysis map for the omitted vectors is
injective on $\operatorname{ran}P$. Thus a synthesis matrix of
omitted rays has nullity at least three. On the other hand
$$
 O+(I-P-M)=P+Q+C+E
$$
where $I-P-M$ is a projection. The nullity of the synthesis matrix on
the left is at most two, by the intersection dimensions for $P,Q$
and $C,E$ on the right. Removing the columns of the added projection
cannot increase nullity. This is a contradiction.

### Two edges with one common group of rank four

Suppose there are just two edges and one has $q=4$. For this paragraph
use $P$ for the triple type at that edge, still labelled $45$, with
other edge $35$ of size three. The common row 5 has exactly four
singles since it also contains all seven rays of the two common groups.
Thus $K=A_5$ is fixed for all roots in $P$, and $E=J-K$ has rank
three. Here $a_4=a_5=4$, $J$ has rank seven, and $C,E$ have disjoint
ranges since the two retained single projections span $J$. We have
$p\le4$ by considering the other edge, $T_Q=0$, and
$$
 \operatorname{rank} C\le 4-p+\lfloor p/3\rfloor.
$$
For $p=3$ improve this to one by the preceding paragraph.

Choose $x\in P$ minimizing $h$. Write $A=A_4$ and let $z_j$ be the
orthonormal negative directions with $(A+K)z_j=(1-u_j)z_j$, for
$j=1,2,3$. Put
$$
 k_j=Kz_j/\sqrt{(1-u_j)/2},\qquad
 v_j=(J-A)z_j/\sqrt{(1+u_j)/2}.
$$
These are orthonormal bases of $\operatorname{ran} K\cap w^\perp$
and $\operatorname{ran}(J-A)$, respectively. Indeed $A-K$
anticommutes with $A+K-J$ on $J$, so it has zero matrix entries
between any two negative directions.

Write $\alpha_j=\|Cv_j\|^2$ and $\beta_j=\|Pk_j\|^2$.
Then $\sum\alpha_j\le\operatorname{rank}C$ and
$\sum\beta_j\le(p-1)(1-h)$. The second bound follows by subtracting
$\langle w,Pw\rangle\ge1-h$ from $\operatorname{tr}(PK)$, since each
ray of $P$ has squared $K$-projection at most $1-h$ by the choice of
$x$. Because $P\perp E$ and $E=J-K$, the compression bound on $B$ gives
$$
 \langle z_j,Bz_j\rangle\le
 \tfrac{1+u_j}{2}(1+\alpha_j)+\tfrac{1-u_j}{2}\beta_j.
$$
Consequently
$$
 \frac{1-h}{1+h}\le\sum_j[(1+\alpha_j)f(u_j)+\beta_j g(u_j)],
 \qquad f(u)=u(1-u^2)/4,\qquad g(u)=u(1-u)^2/4.
$$
The respective maxima are $1/(6\sqrt3)$ and $1/27$. For $p=3,4$
the upper bound $4/(6\sqrt3)+3/27<1/2$ is impossible. For $p=2$
the $\alpha_i$ sum to at most two and are individually at most one.
Taking $j$ maximizing $g(u_j)$, the right side is at most
$$
 4\max f+\min_i f(u_i)+(1-h)g(u_j)
 \le \frac{2}{3\sqrt3}+f(u_j)+\frac23 g(u_j)+\frac{1/3-h}{27}.
$$
But $2/(3\sqrt3)<77/200$ and
$$
 f(u)+\tfrac23g(u)=\frac{5u-4u^2-u^3}{12}
 \le\frac{17u/4-4u^2+1/4}{12}\le\frac{353}{3072}<\frac{23}{200}.
$$
The first inequality uses the tangent $u^3\ge3u/4-1/4$. Thus the bound
is strictly less than $1/2+(1/3-h)/27\le (1-h)/(1+h)$.
Hence $p=1$. At the other edge this gives $y=1$, excluded by **sy1**.

### Two edges each of size three

If either triple type has a single member, use **sy1** at the other
one. Hence both have ranks at least two. The spans of each triple
group and its opposite are orthogonal to the corresponding span for
the other edge. Each span has dimension at least six for a triple
group of size three or four, by the intersection bound just proved
for size three and the trace bound for size four. Thus one triple
group has size two. Use its edge as $45$. If both have size two,
choose $P$ to maximize $\operatorname{tr}(PQ)$ over the two
choices. Choose $x\in P$ minimizing $h$.
The case $y=2$ is excluded by **mp2**, the case $y=4$ by
**small24**. Hence $y=3$.

### The last case

Label the two triple groups $P=123$ and $Y=124$, with sizes two and
three respectively. Their opposite groups are $Q=45$ and $V=35$,
each of size three. Write $\mathcal A=\operatorname{span}(P,Q)$,
$\mathcal B=\operatorname{span}(Y,V)$. We have an orthogonal
decomposition into these spaces of dimensions five and six. Consequently
no doubles of type $15,25$ or $34$ can occur, as each would be
perpendicular to both spaces.

In particular $E=V$, while $C$ consists of $Y$ and at most one
additional double of type $14$ or $24$. If there is none, the two
tests **w311** and **w312** below give contradictions. Thus, up to
swapping labels 1 and 2, there is exactly one double of type $14$.
Since $C$ has size four, $a_4=4$ and $A_4=J-C$. The five singles in
row 5 span $J-E$. If $a_5=5$, both $A_4,A_5$ contain $J$ applied to
the entire two-dimensional range of $P$. The intersection bound
$r\le a_4-\ell$ precludes this. Hence $a_4=a_5=4$.

Write $K=A_4$, $A=A_5$. As in the case $q=4$, $K$ has rank four
and $J-K=C$ is perpendicular to $P$. The difference here is that
$J$ has rank eight, and $V$ is a rank-three subprojection of $J-A$.
Since $A,K$ intersect in dimension one, their common kernel within
$J$ is a line. That line lies in $V$. Indeed $C,V$ have ranks four
and three in the six-dimensional space $\mathcal B$ and their
intersection is contained in the common kernel.

Use the three negative directions and the vectors $k_j,v_j$ from
the calculation for $q=4$, now with these $K,A$. The $k_j$ still
form an orthonormal basis of $\operatorname{ran} K\cap w^\perp$.
The $v_j$ are orthonormal in $\operatorname{ran}(J-A)$ and
perpendicular to the common kernel, since each $z_j$ is perpendicular
to it. Thus the new coefficients $\alpha_j=\|Vv_j\|^2$ sum to at
most two. The coefficients $\beta_j=\|Pk_j\|^2$ again sum to at most
$1-h$ since $p=2$. With $JBJ\preceq J(P+C+V)J$ we get
$$
 \frac{1-h}{1+h}\le\sum_j[(1+\alpha_j)f(u_j)+\beta_j g(u_j)] .
$$
The strict upper bound already proved for $p=2$ applies unchanged,
giving a contradiction. This completes the proof. $\square$

## Verification details

Use the integer checker `python -I five.py` with the four-row checker
and local certificates in this folder. Tests use the same moment
conventions and the same absolute residual bound of eleven. The
**c4u12h3** test uses the symmetric model of the four-row theorem,
excluding $c\ge4$, $a_4+a_5+c\ge12$ and
$\operatorname{tr}(U+V)\le3$ together.

All other tests have $q=c$ with $c=2$ or $3$, so the retained common
group consists entirely of doubles and $T_Q=0$. The moments on
letters 0 through 13 are the retained groups, $W=xx^*$ and $R=ww^*$,
as in the four-row proof. In particular $4I-2B-A_4-A_5$ and $2I-B$
are positive by $L+2O=3I+T$. Average over all cover permutations and
the exchange of rows 4 and 5.

In **mc2** and **mp2** the letters 14 to 17 are $P,M,C,E$ in order.
They have the stated orthogonalities, in particular $P$ is
orthogonal to $M,C,E$ and $C,E$ are orthogonal to $W,R,Q$ and to
$A_4,A_5$ respectively. Also $PW=W$. The new positive operators are
$$
 P-W,\qquad I-P-M,\qquad I-C-Q-A_4,\qquad I-E-Q-A_5,
 \qquad O-B,\qquad 3I-3P-2M .
$$
Here $O=2P+Q+M+C+E-I$ and the last operator is $3(I-P-M)+M$.

In the other tests separate the triples $Y_4,Y_5$ of $C,E$ as
letters 18 and 19. Letters 15 through 17 now represent only the
doubles $M',C',E'$ of $M,C,E$. Thus $M=M'+Y_4+Y_5$,
$C=C'+Y_4$ and $E=E'+Y_5$. All triple projectors are orthogonal to
one another and to $M'$, since each triple takes at least two of
labels 1, 2 and 3. There is no triangle with one ray from each of
$M',C',E'$, since this would take six labels. The last positive
operator above is replaced by
$$
 3I-3P-2M'-C'-E'-2Y_4-2Y_5,\qquad
 3I+P+Y_4+Y_5-2B-A_4-A_5 .
$$
The first is the sum of all single projectors of rows 1, 2 and 3.
The second is positive by $L+2O=3I+T$.

The following equations explain the added scalar moment rows. Let
$Z=\operatorname{tr}(Y_4 E'+Y_5 C')$. Then
$$
 Z=\operatorname{Re}\operatorname{tr}(MCE),\qquad
 K=\operatorname{tr}(TD)=\operatorname{tr}(PQ)+Z.
$$
Indeed, in the first expansion three distinct rays would require six
labels. The only possible repeated indices come from triples in
$M\cap C$ or $M\cap E$ as sets. Next,
$$
 G=\operatorname{tr}(O^3-O)=6K,\qquad
 F=\operatorname{tr}(O^2-O)\le3K,\qquad
 \operatorname{tr}((O-B)^2-(O-B))\ge0.
$$
For the first identity expand using $I+O=D+2T$.
Individual weights one and two give zero, and terms on three distinct
rays vanish since two must share a row. A pair with weights $a,b$
contributes $3ab(a+b-2)$ times the squared overlap. Only a triple
and a double can contribute, with coefficient six. The inequality for
$F$ follows from $G-2F=\operatorname{tr}(O(O-I)^2)\ge0$. The last
inequality counts squared overlaps of distinct unretained omissions.

Use these bounds together with
$$
 9\operatorname{tr}(PQ)\le cp,\quad |B|\ge7,\quad
 p+\operatorname{tr}M\le10,\quad
 1000b\le193\lfloor(10-c)/2\rfloor,\quad
 11\le a_4+a_5+c\le12 .
$$
The test **mc2** uses $c=2$ and $a_4+a_5+c=12$.
The remaining tests use $c=3$. For **mp2** we have $p=2$,
$\operatorname{tr}(PQ)\ge Z$ by root type choice,
$\operatorname{tr}(PQ)\ge2h$ by choice within that type, and at least
four members of $C,E$ in total from the other triple group and its
opposite doubles.

In the model separating triples put $u=\operatorname{tr}(C'+E')$.
We use $p,y\le4$, $y\ge1$, $u\ge3$ and
$$
 y/4\le Z\le y/3,\qquad p/4\le\operatorname{tr}(PQ),\qquad
 h\le\operatorname{tr}(PQ).
$$
These follow from the three opposite contacts at each triple and its
angle bound. Test **sy1** fixes $y=1$. Test **z12** fixes the case
where both $C,E$ contain triples, namely $p=1$, $y=2$, $u=6$ and
$a_4+a_5+c=11$ since $C,E$ both have rank four. Test **small24**
uses $p=2,y=4,u\le6$. For both tests choose $x$ minimizing $h$ in
its type to ensure $\operatorname{tr}(PQ)\ge p h$.

Tests **w311** and **w312** use $p=2,y=3,u=3$ and
$a_4+a_5+c=11$ or $12$ respectively. They use
$\operatorname{tr}(PQ)\ge2h$ by the choice of $x$,
$27h\ge7$ by $b\le1/\sqrt3$, and $Z\le3\operatorname{tr}(PQ)$
because $Z\le1$ while $\operatorname{tr}(PQ)>1/2$.
