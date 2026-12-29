# The state excludes three singleton events in an eleven

**Theorem.** Take any eight events $I$ in one positive context of a
three-context GHZ realization facing a ten. The source and remaining
context have arbitrary sizes. In either field and every dimension,
$$
H=3\sum_{i\in I}\sqrt{p_i}<7.959,\qquad
9\sum_{i\notin I}p_i>1.080319 ,
$$
where the omitted sum is in the source context.
In particular, in any eleven facing a ten, **at most two events**
have probability at most $1/25$. Hence at most two events can be
singletons in either direction combined, by the
[leaf bound](../../exclusions/20-single-neighbour.md). This counts
events, so a singleton in both directions still counts once. No
assumption of maximality, minimality or lower degree is needed.

The proof below uses no enumeration. A trace estimate alone gives
$H<7.9663$. The state equation supplies a further squared norm which
removes the remaining interval.

## Why the singleton bound applies to an eleven

The [four-sector argument](../../exclusions/20-single-neighbour.md)
gives the needed probability bound without specifying the source
size. Let an event $a$ of mass $x$ see only $b$ of mass $y$. This
contact has nonzero overlap by positivity and the state sum.
Use four orthogonal parts of the state. They are $f_a$, the
remaining summands of the source seeing $b$, the summands of the
third context seeing $b$, and the residual. Orthogonality follows
from triangle freedom and the fact that each sum projects the state.
Their inner products against the unit vector of $b$, phased toward
the state, are
$$
x/\sqrt y,\qquad (y-x)/\sqrt y,\qquad \sqrt y,\qquad -\sqrt y.
$$
Bessel on the first part gives $x\le y$. On the other three parts
combine Bessel with Cauchy, using their total mass $1-x$. This yields
$$
y\ge x+\frac{(3y-x)^2}{1-x},\qquad 9y^2-(1+5x)y+x\le0 .
$$
Zero parts can simply be omitted. The discriminant
$(1-x)(1-25x)$ must be nonnegative and $x\le1/9$. This proves
$x\le1/25$ in either direction.

## Reflection and the variance threshold

Use the [reflection compression](AUDIT_HIGH_FLOOR.md) with eight rows.
Let $Y$ have entries $-1$ on contacts from $I$ to the ten and $+1$
elsewhere, with any triangle-free extension allowed.
Write $Q=\operatorname{diag}(q_j)$ for the probabilities in the ten
and $F$ for the eight-by-ten real part of the reflection through the
third span, compressed between unit event frames phased toward the
state. It is a contraction. Summing the contact and noncontact
entries against the state gives $H=\langle F,Y\sqrt Q\rangle_F$.
For $M=YQY^\top$ and any positive definite $L$, Cauchy gives
$$
2H\le\operatorname{tr}L^{-1}+\operatorname{tr}LM,\qquad
H\le\operatorname{tr}\sqrt M.
$$
The second bound follows by the eigenbasis choice
$L=(M+\epsilon I)^{-1/2}$ as $\epsilon$ decreases to zero.

Suppose $H\ge7.959$. The diagonal of $N=9M$ is nine. Then
$$
R=\sum_{i<j} N_{ij}^2<16.5 .
$$
Indeed, take $b=1.264$. If a singular value of $Y\sqrt Q$ is at
least $b$, the trace bound gives $H\le b+\sqrt{7(8-b^2)}<7.959$
by Cauchy and monotonicity. Otherwise use $a=.956$ and
$$
\sqrt z\le a+\frac{z-a^2}{2a}
-\frac{(z-a^2)^2}{2a(a+b)^2}\qquad(0\le z\le b^2),
$$
with equality when $b$ is replaced by $\sqrt z$. Since
$\operatorname{tr}M=8$ and $\operatorname{tr}(M-I)^2=2R/81$,
for $R\ge16.5$ we get
$$
H\le8a+\frac{8(1-a^2)}{2a}
-\frac{33/81+8(1-a^2)^2}{2a(a+b)^2}<7.959 .
$$
All decimals are exact.

## A column aligning every pair within parity classes

Split the eight rows by parity of the number of negative signs.
With class sizes $s,8-s$, there are $m=12+(4-s)^2$ pairs
in the same class. In $G=YY^\top$ their entries are two modulo
four, while the other entries off the diagonal are zero modulo four.
Every entry changes by at most one when passing from $G$ to $N$,
since the column deficits $d_j=1-9q_j$ are nonnegative and sum to
one. Hence $R\ge m$. In fact $2\le s\le6$, every same-class
product in $G$ has magnitude two, and every cross-class product
is zero. A larger magnitude would contribute at least 25 instead
of one on a same-class pair, or at least nine outside these pairs.

For a same-class pair $i,k$ let $z_{ik}$ be the total deficit of
columns for which $Y_{ij}Y_{kj}$ disagrees with the sign of $G_{ik}$.
Then $|N_{ik}|=1+2z_{ik}$, so
$$
\sum z_{ik}\le(R-m)/4<(16.5-m)/4 .
$$
This sum is the deficit-weighted mean number of disagreements in
a column. If $m>12$ the mean is below one and some column agrees
everywhere. For $m=12$ suppose no column does. The mean is below
$9/8$, so columns with exactly one disagreement carry more than
$7/8$ of the total deficit.

All these columns disagree on **the same pair**. In fact the set
of pairs where two columns give different sign products consists
of a cut inside each class, separating rows where the two signs
agree from those where they differ. Each class has size four, so
a nonempty such set has at least three members. Two different sole
disagreements would give just two. Thus one $z_{ik}>7/8$, giving
$R>11+(1+2\cdot7/8)^2>16.5$, a contradiction.

## Tangency at a block matrix

Flip row signs to make a column agreeing everywhere positive.
This preserves the trace bound and the first inequality above by
flipping the corresponding rows of $F$ as well. Every same-class
off-diagonal entry of $N$ is now at least one.
Let $N_0$ have a block $8I_k+J_k$ on each class of size $k$
and zero off the blocks, with $J_k$ the all-ones matrix.
The matrix $L=(N_0/9)^{-1/2}$ has negative off-diagonal entries
inside each class and zero between classes. Consequently
$\operatorname{tr}LM\le\operatorname{tr}(LN_0/9)$, and
$$
H\le H_0:=\operatorname{tr}\sqrt{N_0/9}
=\frac{6\sqrt8+\sqrt{8+s}+\sqrt{16-s}}3
\le\frac{6\sqrt8+2\sqrt{12}}3 .
$$
For $s=2,6$ this gives $H_0<7.959$. Thus both sizes are in
$\{3,4,5\}$ and $H_0<7.96626$.

## The unused square

Keep the row signs $\theta_i$ of the preceding normalization in a
diagonal matrix $\Theta$. From now on $Y,F,M,N$ refer to the
normalized matrices. Write $u_i=3\sqrt{p_i}\le1$ and
$B=\sqrt{N_0}$. Let $r_i$ be the row sums of $Y$, and put
$$
w=Yd,\qquad e=r-w-B\Theta u,\qquad Z=\sum z_{ik}
$$
where $Z$ sums over same-class pairs. The state equation is
$F\sqrt q=\Theta u/3$, writing $\sqrt q$ for the column of square
roots of probabilities in the ten. Since $L^{-1}=B/3$ and
$Yq=(r-w)/9$, applying the matrix inside the norm below to the
unit vector $\sqrt q$ gives
$$
\frac{e^\top L e}{81}
\le\|L^{1/2}Y\sqrt Q-L^{-1/2}F\|_F^2
\le\operatorname{tr}LM+\operatorname{tr}L^{-1}-2H .
$$
Here $L=3B^{-1}$ has least eigenvalue at least
$3/\sqrt{13}>.83$. In a block of size $k$ its off-diagonal entries
are $-c_k$ where
$$
c_k=\frac3k\left(\frac1{\sqrt8}-\frac1{\sqrt{8+k}}\right),
\qquad36c_k>1.64.
$$
Since $N_{ij}=1+2z_{ij}$ for distinct rows in one block, multiplying
the last norm bound by 81 and moving the trace loss to the left gives
$$
.83\|e\|^2+1.64Z\le162(H_0-H)<1.18 . \tag{1}
$$
In particular $Z<.72$ and $\|e\|<1.2$.

## The row signs must agree inside each class

Suppose a class of size $k$ contains both signs of $\theta_i$.
For any opposite-sign pair $i,j$ there, $r_i-r_j$ is a multiple of
four by parity. The corresponding entries of $B\Theta u$ differ
in absolute value by $\sqrt8(u_i+u_j)$ since the constant part of
the block cancels. This lies between $1.959\sqrt8$ and $2\sqrt8$,
at distance greater than $1.54$ from any multiple of four. Since
$|w_i-w_j|\le2z_{ij}$ we obtain
$$
|e_i-e_j|+2z_{ij}>1.54 .
$$
There are $m'\ge k-1$ such pairs. The sum of $(e_i-e_j)^2$
even over all pairs of this class is at most $k\|e\|^2$. Therefore
Cauchy gives
$$
\|e\|^2\ge\frac{m'}k\left(1.54-\frac{2Z}{m'}\right)^2
\ge\frac23(1.54-Z)^2.
$$
But $.83\cdot(2/3)(1.54-Z)^2+1.64 Z>1.18$ for all real $Z$,
contradicting (1).

We may now take $\Theta=I$. Indeed reversing every sign of a whole
class preserves the within-class products and just changes the same
signs in $e$, since $B$ commutes with these reversals. Thus we return
to the original physical signs.

## No common column and the final contradiction

In a class of size $k$ the entries of $Bu$ lie between
$\sqrt{8+k}-.041\sqrt{13}$ and $\sqrt{8+k}$, since
$\sum_i(1-u_i)=8-H\le.041$ and $B$ has nonnegative entries.
As $|w_i|\le1$ and $|e_i|<1.2$, each even integer $r_i$ lies
strictly between zero and six. Hence the even-degree class has
row sum two and degree four. The odd-degree class has row sum four
and degree three. Call their sizes $s,t$ respectively.

Two lists of degree four intersect in two places, two of degree
three in one, and two of different degrees in one. This follows
by converting their sign products $2,2,0$ to Hamming distances.
**No column belongs to all eight lists.** Otherwise the degree-three
lists use $2t$ disjoint additional positions. Each degree-four list
must use three positions outside these and the common column. At
most $9-2t\le3$ positions are available, forcing impossibility or
equal degree-four lists.

Use bars with subscripts $s,t$ for class means. A column meeting
$a$ and $b$ rows of the two classes contributes
$a(s-a)+b(t-b)$ disagreements. Since $(a,b)\ne(s,t)$,
$$
a/s+b/t\le 1+\big(a(s-a)+b(t-b)\big)/3 .
$$
Indeed, if both counts are endpoints the assertion follows at
once. Otherwise choose a count strictly between endpoints. Its
fraction is bounded by its disagreement count divided by three,
and the other fraction is at most one. After weighting columns by
$d_j$, the sign means therefore satisfy
$\bar w_s+\bar w_t\ge-2Z/3$.

The sum of the two means of $Bu$ is at least
$$
\sqrt{8+s}+\sqrt{8+t}
-.041\max_{k=s,t}\frac{\sqrt{8+k}}{k}>6.922-.046 .
$$
The row sums contribute two and four. Consequently
$$
\bar e_s+\bar e_t\le-.876+2Z/3<0,\qquad
\|e\|^2\ge\frac{st}{8}(.876-2Z/3)^2
\ge\frac{15}{8}(.876-2Z/3)^2 .
$$
This contradicts (1) since
$.83\cdot(15/8)(.876-2Z/3)^2+1.64Z>1.18$ for all real $Z$.
Both strict quadratic comparisons follow by negative discriminant.

Thus $H<7.959$. If the omitted scaled mass were at most
$1.080319$, the eight scaled probabilities $9p_i\in[0,1]$ would
sum to at least $7.919681$. Concentrating the deficit gives
$H\ge7+\sqrt{.919681}=7.959$, a contradiction. Three probabilities
at most $1/25$ would have scaled sum at most $27/25=1.08$.

Run `python3 -B -S eight_row_strict.py` for the
[rational checks](eight_row_strict.py) of the scalar inequalities.
