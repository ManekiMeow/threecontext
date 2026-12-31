# An omission bound from the full fourth-order path conditions

**Claim.** Suppose a four-cover graph has a feasible formal path table at
the cover dimension. Require all full-basis identities through degree
four and allow every clique remainder as an endpoint. If an odd list
of full bases contains each vertex an odd number of times, every vertex
is absent from at least eight of the listed bases. In particular at
least thirteen bases are necessary. This argument uses neither the
repeated-vertex factorization nor the rank-two bound. It also works
with a vertex at the first endpoint throughout.

The proof adapts the [analytic omission argument](../parity_omissions.md)
to positive operators on a real space at a single root. The key is
that some specific cliques of the graph give enough positivity to
replace an argument using products of orthogonal projections.

## The root space

Fix a vertex $x$. Quotient the real middle span of the identity and
vertex letters by the kernel of $M_{P_x,I}$ and use this matrix as the
inner product. Write $u$ for the identity column and $f_y$ for the
$P_y$ column. The vector $u$ has norm one. The form $M_{P_x,P_y}$
is positive and at most $M_{P_x,I}$, by summing over the cover of $y$.
Thus it is represented on the quotient by a positive contraction $E_y$.
The operators sum to the identity on every full basis, and to at most
the identity on every clique.

Cyclic reductions give
$$
 E_yu=f_y,\qquad
 \langle f_y,E_y f_y\rangle=\|f_y\|^2=p_{xy},\qquad E_y f_y=f_y.
$$
The last equality uses positivity of $I-E_y$. For any orthogonal clique
$C$ the operator $E_C=\sum_{y\in C}E_y$ satisfies $E_Cu=f_C=\sum_{y\in C}f_y$
and $E_C f_C=f_C$, since every summand annihilates the other summands'
fixed vectors. If two disjoint cliques form a clique together, each
operator kills all vectors fixed by the other. In particular $f_x=u$,
since these two unit vectors have inner product one.

## Six omitted labels

Write $n$ for the odd number of listed bases, called labels. Each vertex
belongs to the class $A$ of the labels containing it. These classes are
cliques since $A$ is nonempty. Use $E_A$ for the class operator and
$g_A=E_Au$ for its output at the root. Two distinct classes sharing a
label have union a clique. The four covers sum to $4I$ and the label
resolutions yield
$$
 \sum_A h_A E_A = h I,\qquad h_A=(|A|-1)/2,\qquad h=(n-4)/2.
$$
Here $h_A$ are nonnegative integers and $h$ is a half-integer. Take
a root in a positive-weight class $F$, which exists by the identity.
Then $g_F=u$. Applying the identity to $u$ gives a second positive-weight
class $B$ with $g_B\ne0$. Applying $E_B$ to the resulting equality gives
$$
 (h-h_F-h_B)g_B=\sum_{C\notin\{F,B\}} h_C E_B g_C.
$$
The left side is nonzero. Any contributing class on the right is
disjoint from $F$ and $B$ as a label set, so at least six labels lie
outside $F$ and $n\ge9$.

Suppose $|F|=n-6$ and let $J$ be the remaining six labels. The preceding
argument shows that every other positive-weight class with nonzero
$g_B$ is a triple of $J$, paired with its complementary triple $C$.
The only contributing class in the last display is $C$, giving
$$
 E_Bg_C=g_B/2,\qquad E_Cg_B=g_C/2.
$$
Thus the two outputs in each active split $p=\{B_p,C_p\}$ have equal
squared norm $w_p>0$ and inner product $w_p/2$. Distinct splits give
mutually orthogonal planes because their triples intersect. Set
$b_p=g_{B_p}/\sqrt{w_p}$ and $c_p=g_{C_p}/\sqrt{w_p}$. Taking the
weighted identity at $u$ gives
$$
 \sum_p w_p=3/4,\qquad
 z_p=(b_p+c_p)/\sqrt3,\quad y_p=b_p-c_p,\quad
 u=\tfrac2{\sqrt3}\sum_p\sqrt{w_p}z_p .
$$
The $z_p,y_p$ form orthonormal lists with orthogonal spans $Z,Y$.
Use $v=(\sqrt{w_p})_p$, $W=\operatorname{diag}(w_p)$ and
$\sigma_{jp}=1$ for $j\in B_p$, $-1$ for $j\in C_p$.

## Compression

Separate the rank-one projector onto $b_p$ from $E_{B_p}$, and the one
onto $c_p$ from $E_{C_p}$. The remainders are positive since the
selected unit vectors are fixed by their respective contractions.
Call all remaining terms residual, including unchanged class operators.
The selected projectors sum to $3I/2$ on $Z$ and $I/2$ on $Y$.

A residual term carrying at least two labels of $J$ annihilates $u$.
Indeed its class meets $F$, has zero output, or is an active triple
whose entire output has just been separated. For each label $j$ the
residual terms carrying $j$ annihilate the selected vectors carrying
$j$, by the label resolution. In the plane of split $p$ their ranges
therefore project onto the line
$$
 \tfrac12(z_p-\sqrt3\sigma_{jp}y_p).
$$
A term carrying multiple labels can use only columns where those labels
have the same sign. For three or more labels at most one column is
available. Orthogonality to $u$ then forces its entire compression to
$Z\oplus Y$ to vanish.

For a pair $e\subset J$ write $R_e$ for the sum of residual terms
carrying exactly $e$ in $J$. These are unchanged classes. Put
$R=\sum_e R_e$ and write its compression to $Z\oplus Y$ as
$$
 C=\begin{pmatrix}X&N\\N^*&L\end{pmatrix}.
$$
We have $Xv=0$. Subtracting the four cover resolutions from the six
label resolutions in $J$ gives $2I=\sum_A(|A\cap J|-1)E_A$. On $Y$
the selected terms contribute $I$, pair terms contribute $L$, and
all other contributions vanish or are negative. Hence $L\succeq I$.

Let $g_{pp}=1$ and $g_{pq}=\tfrac12\sum_{j\in J}\sigma_{jp}\sigma_{jq}$
for $p\ne q$. The two columns of distinct splits have the four sign
patterns with counts $2,2,1,1$. Only the patterns of multiplicity two
can accommodate a pair $e$. In those patterns the sign product equals
$g_{pq}=\pm1$. The line restriction above thus gives
$$
 L_{pq}=3g_{pq}X_{pq}.
$$

## The incomplete cliques that close the argument

Take $D$ acting by $3W$ on $Z$, $W$ on $Y$ and zero elsewhere. Equivalently
$$
 D=2\sum_p w_p(b_p b_p^*+c_p c_p^*).
$$
For each active split $p$, the only pairs $e$ that can contribute to
$Rb_p$ are the three pairs inside $C_p$. The three corresponding
vertex groups form a single orthogonality clique since those pairs
intersect. Thus $Q_p=\sum_{e\subset C_p}R_e$ is a positive contraction
by the clique-remainder test. Hence
$$
 \|Rb_p\|^2=\|Q_pb_p\|^2\le\langle b_p,Q_pb_p\rangle
 =\langle b_p,Rb_p\rangle.
$$
Exchange $B_p,C_p$ to obtain the same inequality at $c_p$. Summation
gives $\operatorname{tr}(D R^2)\le\operatorname{tr}(D R)$. This is
precisely the estimate needed despite the class operators being
general positive contractions.

Compression of squares and the relation between $L,X$ give
$$
 12\operatorname{tr}(WX^2)=3\operatorname{tr}(WX^2)+\operatorname{tr}(WL^2)
 \le\operatorname{tr}(D R^2)\le\operatorname{tr}(D R)=6\operatorname{tr}(WX).
$$
For $M=W^{1/2}\sigma^*\sigma W^{1/2}$, use $L\succeq I$ and expand entries:
$$
 6\operatorname{tr}W\le\operatorname{tr}(ML)
 =12\operatorname{tr}(WX)+6v^*Xv=12\operatorname{tr}(WX).
$$
Combining these inequalities yields
$$
 \operatorname{tr}(W(X-I/2)^2)
 \le\tfrac14\operatorname{tr}W-\tfrac12\operatorname{tr}(WX)\le0 .
$$
Thus $X=I/2$, contradicting $Xv=0$.

All omission counts are even, giving at least eight. For $n=9$ only
singletons remain, contradicting the weighted identity. For $n=11$
only singletons and triples remain. Their sums are $I/2$ and $7I/2$
respectively. A nonempty singleton class is impossible since choosing
the root there would give a unit fixed vector of an operator bounded
by $I/2$. The total singleton sum is nonzero, a contradiction.
